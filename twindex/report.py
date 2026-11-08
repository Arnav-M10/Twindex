"""Untrusted, certificate-first evidence reports across the supported backends."""
import hashlib
import json
from pathlib import Path

from . import __version__
from .certificate import parse_certificate, read_certificate_json
from .checker import Verdict, check_certificate
from .rational import format_rational, parse_rational


def _adapter(cert):
    if not isinstance(cert, dict):
        raise ValueError('certificate must be an object')
    kind = cert.get('kind')
    if kind in ('witness', 'pair'):
        c = parse_certificate(cert)
        p = c.problem
        ws = [(w.theta, w.p) for w in c.witnesses]
        locations = [str(x) for x in p.sensors]
        values = [[q(x) for x in p.sensors] for _, q in ws]
        assumptions = 'Monotone semilinear BVP on [0,1]; exact Dirichlet boundary data.'
    elif kind in ('witness2', 'pair2', 'witness_heat', 'pair_heat'):
        if kind.endswith('2'):
            from .elliptic2d import parse_certificate2
            _, p, ws, _ = parse_certificate2(cert)
            assumptions = 'Monotone semilinear elliptic PDE on the unit square; zero boundary.'
        else:
            from .parabolic import parse_certificate_heat
            _, p, ws, _ = parse_certificate_heat(cert)
            assumptions = 'Semilinear heat PDE; exact initial data and zero lateral boundary.'
        locations = ['(' + ', '.join(format_rational(v) for v in s) + ')'
                     for s in p.sensors]
        values = [[q(*s) for s in p.sensors] for _, q in ws]
    elif kind in ('witness_ode', 'pair_ode'):
        from .ode import parse_certificate_ode
        _, p, ws, _ = parse_certificate_ode(cert)
        locations = [f't={t}, {name}' for t, name, _ in p.measurements]
        values = [[p.model.observable(name)(dict(zip(p.model.states, q(t), strict=True)))
                   for t, name, _ in p.measurements] for _, q in ws]
        assumptions = ('Polynomial ODE; affine observables; exact parameter-dependent initial '
                       'values; weighted tube proves existence over the candidate horizon.')
    else:
        raise ValueError('report supports witness/pair certificates for 1-D, 2-D, heat and ODE')
    data = ([y for _, _, y in p.measurements] if kind.endswith('_ode') else list(p.data))
    return p, ws, locations, data, values, assumptions


def _audit_evidence(audit, problem, data):
    if audit is None:
        return None
    import numpy as np

    a = audit.to_dict() if hasattr(audit, 'to_dict') else audit
    if not isinstance(a, dict) or a.get('format') != 'twindex-numerical-audit':
        raise ValueError('numerical_audit must be a numerical audit report')
    metadata = a['problem']
    for key, expected in [('data', data), ('prior', problem.box),
                          ('epsilon', [problem.epsilon] * len(data))]:
        actual = np.asarray(metadata[key], dtype=float)
        expected = np.asarray(expected, dtype=float)
        if actual.shape != expected.shape or not np.array_equal(actual, expected):
            raise ValueError(f'numerical audit {key} does not match certificate')
    if metadata.get('noise_model') != 'componentwise_bounded':
        raise ValueError('numerical audit noise model does not match certificate')
    return a


def write_report(source, output, *, forward=None, numerical_audit=None, depth=6):
    """Replay JSON/dict (or a callable returning one); write Markdown, PNG and JSON.

    ``forward(theta)`` optionally supplies numerical measurement predictions at
    each witness; these never affect the replay verdict. An optional AuditReport
    must match the exact problem's data, prior and noise after float conversion.
    Returns the fresh exact Report. Requires ``twindex[report]`` for plotting.
    """
    if callable(source):
        source = source()
    cert = read_certificate_json(source) if isinstance(source, (str, Path)) else source
    # Freeze a JSON snapshot so source mutations cannot change a report mid-replay.
    encoded = json.dumps(cert, sort_keys=True, allow_nan=False).encode()
    cert = json.loads(encoded)
    replay = check_certificate(cert, depth)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for name in ('report.md', 'observations.png', 'numerical-audit.json'):
        (output / name).unlink(missing_ok=True)
    (output / 'certificate.json').write_bytes(encoded + b'\n')
    digest = hashlib.sha256(encoded + b'\n').hexdigest()
    (output / 'replay.json').write_text(json.dumps(replay.to_dict(), indent=2) + '\n')
    lines = ['# Twindex evidence report', '', f'Exact replay: **{replay.verdict.value}**.',
             '', f'Twindex {__version__}; certificate SHA-256 `{digest}`.', '',
             '[Certificate](certificate.json) · [Exact replay details](replay.json)', '',
             *[f'- {reason}' for reason in replay.reasons], '',
             '**No U claimed.** A small lower bound or failed search proves no uniqueness.', '']
    try:
        problem, ws, locations, data, values, assumptions = _adapter(cert)
    except ValueError as error:
        lines += [f'Problem metadata unavailable: {error}', '',
                  'No certified pair lower bound is reported.']
        (output / 'report.md').write_text('\n'.join(lines) + '\n')
        # A previously generated image must never survive a malformed new input.
        (output / 'observations.png').unlink(missing_ok=True)
        return replay
    audit = _audit_evidence(numerical_audit, problem, data)
    target = (problem.model.params[problem.target] if hasattr(problem.model, 'params')
              else f'theta[{problem.target}]')
    prior = ', '.join(f'[{format_rational(a)}, {format_rational(b)}]'
                      for a, b in problem.box)
    lines += ['## Assumptions', '', assumptions,
              'Noise is deterministic and bounded componentwise, not a statistical interval.',
              f'Exact absolute noise bound: {problem.epsilon}.', '',
              f'Target: {target} (index {problem.target}). Prior: `{prior}`.', '',
              'Model and initial/boundary data (exact input):', '', '```json',
              json.dumps(cert['problem'].get('model', {'model': 'V1_MODEL'}), indent=2),
              '```', '']
    if replay.verdict is Verdict.VALID and cert['kind'].startswith('pair'):
        lines += [f'**Certified L = {cert["claim"]["gap"]}.** '
                  'The target diameter is at least this exact checked gap.', '']
    else:
        lines += ['No certified pair lower bound is reported.', '']
    lines += ['## Observations', '', '| Location / observable | Exact data |', '| --- | --- |']
    lines += [f'| {loc.replace("|", " / ")} | {format_rational(y)} |'
              for loc, y in zip(locations, data, strict=True)]
    lines += ['', '![Observations and candidate samples](observations.png)', '',
              'Candidate samples are polynomial values. Error bars are certified only '
              'for witnesses whose own replay is VALID; consult replay.json for bounds.', '',
              '## Numerical evidence', '']
    if audit is not None:
        (output / 'numerical-audit.json').write_text(json.dumps(audit, indent=2) + '\n')
        lines += ['[Numerical audit](numerical-audit.json): numerical evidence, not proof.',
                  'Its sampled gaps and local rank diagnostics provide no global upper bound.']
    else:
        (output / 'numerical-audit.json').unlink(missing_ok=True)
        lines += ['No numerical audit supplied. Exact replay above is independent of numerics.']
    overlays = []
    if forward is not None:
        import numpy as np
        for theta, _ in ws:
            try:
                pred = np.asarray(forward([float(t) for t in theta]), dtype=float)
                if pred.shape != (len(data),) or not np.all(np.isfinite(pred)):
                    raise ValueError('forward must return a finite measurement vector')
                overlays.append(pred)
            except (ValueError, RuntimeError, ArithmeticError) as error:
                lines += [f'Numerical forward evaluation unavailable: {error}']
                overlays.append(None)
        lines += ['Optional forward overlays are numerical only and do not change the verdict.']
    _plot(output / 'observations.png', data, problem.epsilon, values, replay, overlays)
    (output / 'report.md').write_text('\n'.join(lines) + '\n')
    return replay


def _plot(path, data, epsilon, values, replay, overlays):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(9, 4.5), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    x = list(range(1, len(data) + 1))
    ax.errorbar(x, [float(y) for y in data], yerr=float(epsilon), fmt='ko',
                capsize=3, label='Data ± noise bound')
    reports = replay.details.get('witnesses', [replay.to_dict()])
    for i, row in enumerate(values):
        detail = reports[i] if i < len(reports) else {}
        errors = detail.get('details', {}).get('measurements',
                    detail.get('details', {}).get('sensors', []))
        bounds = ([float(parse_rational(e['error_bound'])) for e in errors]
                  if detail.get('verdict') == 'VALID' and len(errors) == len(data) else None)
        ax.errorbar(x, [float(v) for v in row], yerr=bounds, fmt='x', capsize=2,
                    label=f'Candidate {i + 1}' + (' ± proved error' if bounds else ''))
        if i < len(overlays) and overlays[i] is not None:
            ax.plot(x, overlays[i], '.', label=f'Numerical forward {i + 1}')
    ax.set(xlabel='Observation index (locations in report)', ylabel='Observable value',
           title=f'Twindex exact replay: {replay.verdict.value}; no U claimed')
    ax.legend(fontsize=8)
    fig.savefig(path, dpi=150)
