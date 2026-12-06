"""One-call ODE evidence workflow (untrusted; exact replay decides claims)."""
import csv
import json
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from .checker import Report, Verdict, check_certificate
from .ode import (
    LIMITS_ODE,
    ODEModel,
    ODEProblem,
    _olist,
    _ostrs,
    make_certificate_ode,
)
from .rational import format_rational, parse_rational
from .results import CertifiedResult, Inconclusive, typed_certificate
from .telemetry import SearchTelemetry


@dataclass
class ODEIdentification:
    """Evidence, never an identifiability classification.

    ``incompatible`` means only that the attempted witness was exactly excluded;
    it does not mean the compatible set is empty. ``lower`` is a checked pair
    gap or None. The numerical audit is always evidence, not proof.
    """

    status: str
    lower: Fraction | None
    report: Report
    certificate: dict | None
    paths: dict
    numerical_audit: object | None
    notes: tuple[str, ...]

    def typed(self, *, depth: int = 6) -> CertifiedResult | Inconclusive:
        """Return a freshly replayed CertifiedResult or an unproved outcome."""
        return typed_certificate(self.certificate, self.report, depth=depth)

    def to_dict(self):
        return {
            'status': self.status,
            'lower': None if self.lower is None else format_rational(self.lower),
            'replay': self.report.to_dict(),
            'paths': {k: str(v) for k, v in self.paths.items()},
            'numerical_audit': (None if self.numerical_audit is None
                                else self.numerical_audit.to_dict()),
            'notes': list(self.notes),
        }


def read_ode_model(path, *, with_prior=False, with_estimate=False):
    """Read exactly the certificate problem.model schema, with the same limits.

    A model file may also carry ``"prior": {"NAME": ["LO", "HI"], ...}``, default
    parameter ranges for the CLI, and ``"estimate": {"NAME": "VALUE", ...}``, a
    starting point for the search (e.g. a published fit). Neither is part of the
    model or certificate. ``with_prior=True`` returns ``(model, prior)`` with prior
    a dict of string pairs; ``with_estimate=True`` appends the estimate dict.
    """
    from .ode import _MODEL_ODE_KEYS, _okeys

    raw = json.loads(Path(path).read_text(encoding='utf-8'))
    prior = raw.pop('prior', {}) if isinstance(raw, dict) else {}
    estimate = raw.pop('estimate', {}) if isinstance(raw, dict) else {}
    if (not isinstance(prior, dict) or not all(
            isinstance(v, list) and len(v) == 2 and all(isinstance(e, (str, int)) for e in v)
            for v in prior.values())):
        raise ValueError('prior must look like {"NAME": ["LO", "HI"], ...}')
    if not isinstance(estimate, dict) or not all(
            isinstance(v, (str, int)) for v in estimate.values()):
        raise ValueError('estimate must look like {"NAME": "VALUE", ...}')
    md = _okeys(raw, _MODEL_ODE_KEYS, _MODEL_ODE_KEYS, 'model')
    states = _ostrs(md['states'], 'states', LIMITS_ODE['states'])
    params = _olist(md['params'], 'params', LIMITS_ODE['params'], nonempty=False)
    if not all(isinstance(p, str) for p in params):
        raise ValueError('params entries must be strings')
    rhs = _ostrs(md['rhs'], 'rhs', LIMITS_ODE['states'])
    initial = _ostrs(md['initial'], 'initial', LIMITS_ODE['states'])
    obs = md['observables']
    if (not isinstance(obs, dict) or not obs or len(obs) > 1000
            or not all(isinstance(v, str) for v in obs.values())):
        raise ValueError('observables must be a nonempty object of strings')
    model = ODEModel(states, params, rhs, initial, obs)
    if not (with_prior or with_estimate):
        return model
    for key, given in (('prior', prior), ('estimate', estimate)):
        unknown = sorted(set(given) - set(model.params))
        if unknown:
            raise ValueError(f'{key} names {unknown[0]!r}, which is not a model parameter '
                             f'(parameters: {", ".join(model.params)})')
    out = (model,)
    if with_prior:
        out += ({k: tuple(str(e) for e in v) for k, v in prior.items()},)
    if with_estimate:
        out += ({k: str(v) for k, v in estimate.items()},)
    return out


def read_ode_data(path, *, with_noise=False):
    """Read t,observable,y[,noise] exactly. with_noise returns (rows, bounds).

    A noise-bearing CSV requires with_noise=True to prevent silently dropping bounds."""
    with open(path, newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        found = reader.fieldnames
        # Common header spellings; 'sigma' is deliberately absent (a statistical
        # standard deviation is not a hard noise bound).
        aliases = {'time': 't', 'obs': 'observable', 'output': 'observable',
                   'variable': 'observable', 'value': 'y', 'measurement': 'y'}
        fields = None if found is None else [aliases.get(f.strip().lower(), f.strip().lower())
                                             for f in found]
        if (fields is None or len(fields) != len(set(fields))
                or set(fields) not in ({'t', 'observable', 'y'},
                                       {'t', 'observable', 'y', 'noise'})):
            raise ValueError('CSV must have columns t,observable,y[,noise] (one row per '
                             f'measurement); found columns: {", ".join(found or [])}')
        reader.fieldnames = fields
        has_noise = "noise" in fields
        if has_noise and not with_noise:
            raise ValueError("noise column requires with_noise=True")
        rows, noise = [], []
        for row in reader:
            if None in row or any(v is None or not v.strip() for v in row.values()):
                raise ValueError('CSV must contain complete t,observable,y rows')
            rows.append((parse_rational(row['t']), row['observable'], parse_rational(row['y'])))
            if has_noise:
                bound = parse_rational(row['noise'])
                if bound <= 0:
                    raise ValueError('noise must be positive')
                noise.append(bound)
            if len(rows) > LIMITS_ODE['measurements']:
                raise ValueError('too many measurements')
    if not rows:
        raise ValueError('CSV must contain measurements')
    return (tuple(rows), tuple(noise) if has_noise else None) if with_noise else tuple(rows)


def identify_ode(model, measurements, epsilon, box, target=0, *, estimate=None,
                 output=None, starts=2, max_iter=60, seed=0, fit_options=None, noise=None,
                 telemetry=None):
    """Fit a witness, seek twins, and optionally write certificate + evidence report.

    Exact inputs follow ODEProblem; ``target`` may also name a model parameter.
    Requires [general], plus [report] when output is requested. Numerical failures
    are inconclusive; exclusions apply only to the attempted parameter vector.
    No outcome proves uniqueness or a global upper bound.
    """
    from .general import audit_model
    from .solver_ode import find_pair_ode, fit_witness_ode, ode_forward

    if isinstance(target, str):
        if target not in model.params:
            raise ValueError(f'unknown target parameter {target!r}')
        target = model.params.index(target)
    problem = ODEProblem(model, tuple(measurements), epsilon, tuple(box), target, noise)
    options = dict(fit_options or {})
    depth = options.get('depth', 6)
    if type(depth) is not int or depth < 0:
        raise ValueError('depth must be a nonnegative integer')
    theta = None if estimate is None else tuple(parse_rational(v) for v in estimate)
    if theta is not None and (len(theta) != model.num_params or any(
            not a <= t <= b for t, (a, b) in zip(theta, problem.box, strict=True))):
        raise ValueError('estimate must have one entry per parameter and lie in prior')
    # Invalid controls are input errors, not evidence that search failed.
    for value, name in ((starts, 'starts'), (max_iter, 'max_iter')):
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer')
    if type(seed) is not int or seed < 0:
        raise ValueError('seed must be a nonnegative integer')
    notes = ['No U claimed; failure or a small L proves no identifiability.',
             'Incompatible means the attempted witness only, never the whole prior.']
    stats = SearchTelemetry('identify_ode')
    audit = None
    cert = None
    rep = Report(Verdict.INCONCLUSIVE, ('No witness certified.',))
    failures = (RuntimeError, ArithmeticError)
    if theta is not None:
        try:
            with stats.stage('candidate_generation'):
                cand, rep = fit_witness_ode(problem, theta, **options)
            cert = make_certificate_ode(problem, [(theta, cand)])
        except failures as error:
            notes.append(f'Witness generation failed: {error}')
    try:
        with stats.stage('numerical_audit'):
            audit = audit_model(ode_forward(problem), [y for _, _, y in problem.measurements],
                                problem.box,
                                [problem.bound(i) for i in range(len(problem.measurements))],
                                estimate=theta, targets=[problem.target],
                                failed=(RuntimeError, ArithmeticError),
                                starts=starts, max_iter=max_iter, seed=seed)
    except failures + (ValueError,) as error:
        notes.append(f'Numerical audit unavailable: {error}')
    if audit is not None:
        if rep.verdict is not Verdict.VALID:
            try:
                reference = tuple(Fraction(f'{float(v):.12f}') for v in audit.local['reference'])
                # Rounding can leave a very narrow prior: clamp exactly to its endpoints.
                reference = tuple(min(b, max(a, t)) for t, (a, b) in
                                  zip(reference, problem.box, strict=True))
                with stats.stage('candidate_generation'):
                    cand, rep = fit_witness_ode(problem, reference, **options)
                cert = make_certificate_ode(problem, [(reference, cand)])
            except failures as error:
                notes.append(f'Best-fit witness generation failed: {error}')
        try:
            with stats.stage('pair_generation'):
                w1, w2, pair_report, _ = find_pair_ode(
                    problem, estimate=theta, starts=starts, max_iter=max_iter,
                    seed=seed, fit_options=options, _audit=audit)
            pair = make_certificate_ode(problem, [w1, w2],
                                        abs(w1[0][target] - w2[0][target]))
            with stats.stage('final_replay'):
                replay = check_certificate(pair, depth)
            if replay.verdict is Verdict.VALID and pair_report.verdict is Verdict.VALID:
                cert, rep = pair, replay
        except failures as error:
            notes.append(f'Pair search: {error}')
    if cert is not None:
        with stats.stage('final_replay'):
            rep = check_certificate(cert, depth)
    lower = (parse_rational(cert['claim']['gap']) if cert is not None
             and cert['kind'] == 'pair_ode' and rep.verdict is Verdict.VALID else None)
    status = ('certified_pair' if lower is not None else
              'witness_only' if rep.verdict is Verdict.VALID else
              'incompatible' if rep.verdict is Verdict.INVALID else 'inconclusive')
    if rep.verdict is not Verdict.VALID:
        for reason in rep.reasons:
            stats.reject(reason)
    stats.data['history'].append({
        'elapsed_seconds': perf_counter()-stats.start,
        'lower': format_rational(lower) if lower is not None else None, 'upper': None})
    for note in notes[2:]:
        stats.reject(note)
    stats.finish(telemetry, termination_reason=status, lower=(
        format_rational(lower) if lower is not None else None),
        replay_verdict=rep.verdict.value,
        certificate_bytes=len(json.dumps(cert).encode()) if cert is not None else 0,
        box_counts=None, volumes=None)
    result = ODEIdentification(status, lower, rep, cert, {}, audit, tuple(notes))
    if output is not None:
        directory = Path(output)
        directory.mkdir(parents=True, exist_ok=True)
        # Clear artifacts from a previous run, including when integration now fails.
        for name in ('certificate.json', 'report.md', 'observations.png', 'replay.json',
                     'numerical-audit.json', 'result.json'):
            (directory / name).unlink(missing_ok=True)
        if cert is not None:
            from .report import write_report
            write_report(cert, directory, numerical_audit=audit, depth=depth)
            result.paths.update({name: directory / filename for name, filename in (
                ('certificate', 'certificate.json'), ('report', 'report.md'),
                ('replay', 'replay.json'), ('figure', 'observations.png'))})
        else:
            (directory / 'report.md').write_text(
                '# Twindex ODE evidence\n\nINCONCLUSIVE: no candidate certificate generated.\n\n'
                + '\n\n'.join(notes) + '\n', encoding='utf-8')
            result.paths['report'] = directory / 'report.md'
            if audit is not None:
                (directory / 'numerical-audit.json').write_text(
                    json.dumps(audit.to_dict(), indent=2, allow_nan=False) + '\n')
        if (directory / 'numerical-audit.json').exists():
            result.paths['numerical_audit'] = directory / 'numerical-audit.json'
        stats.finish(directory / 'search_telemetry.json')
        result.paths['telemetry'] = directory / 'search_telemetry.json'
        result.paths['result'] = directory / 'result.json'
        (directory / 'result.json').write_text(
            json.dumps(result.to_dict(), indent=2, allow_nan=False) + '\n', encoding='utf-8')
    return result
