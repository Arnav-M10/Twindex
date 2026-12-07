"""Import a PEtab (v1) parameter-estimation problem as a Twindex model and data file.

PEtab is the community format for ODE parameter estimation (SBML model plus
condition, observable, measurement and parameter tables). This importer is
untrusted convenience, like the SBML importer it builds on: it writes a model
file and a CSV that you can read, and only the certificate checker is trusted.

One simulation condition becomes one Twindex problem. Estimated parameters
become free parameters with the PEtab bounds as their prior box; all other
parameters are fixed at their PEtab nominal values.

PEtab describes noise statistically (a standard deviation). Twindex needs a
hard bound, so you choose one: ``eps`` (a bound in the observable's transformed
units, e.g. log10 units for log10 observables) or ``sigmas`` (that many
standard deviations, using the problem's noise formula at nominal values).
Log-transformed observables are turned into linear intervals, rounded outward.
"""
from __future__ import annotations

import csv
import math
import re
from fractions import Fraction
from pathlib import Path

from .sbml import SBMLError, sbml_to_model

__all__ = ['PEtabError', 'petab_to_problem']

_PAD = Fraction(1, 10**9)  # relative outward margin for float powers (error ~1e-16)


class PEtabError(ValueError):
    """The PEtab problem uses something outside the supported subset."""


def _table(path):
    with open(path, newline='', encoding='utf-8-sig') as stream:
        return [{k.strip(): (v or '').strip() for k, v in row.items() if k}
                for row in csv.DictReader(stream, delimiter='\t')]


def _number(text):
    try:
        return Fraction(str(text).strip())
    except (ValueError, ZeroDivisionError):
        return None


def _files(problem, key, base):
    value = problem.get(key) or []
    return [base / v for v in ([value] if isinstance(value, str) else value)]


def _power(base, exponent, up):
    """base**exponent as an exact rational, rounded outward (up or down)."""
    value = Fraction(repr(float(base) ** float(exponent)))
    return value * (1 + _PAD) if up else value * (1 - _PAD)


def _power_syntax(text):
    """PEtab math writes powers as ``^``; Twindex expressions use ``**``."""
    return text.replace('^', '**')


def _substitute(text, values):
    if not values:
        return text
    pattern = re.compile(r'\b(' + '|'.join(map(re.escape, values)) + r')\b')
    return pattern.sub(lambda m: f'({values[m.group(1)]})', text)


def _expand_rules(text, rules, obs_id):
    """Replace assignment-rule variables by their definitions (nested, bounded)."""
    for _ in range(20):
        expanded = _substitute(text, rules)
        if expanded == text:
            return text
        text = expanded
    raise PEtabError(f'{obs_id!r}: assignment rules nest too deeply (or are circular)')


def _placeholders(text, kind, obs_id, given, where):
    """Values for observableParameter{n}_{obs} / noiseParameter{n}_{obs} placeholders."""
    names = sorted(set(re.findall(rf'\b{kind}Parameter(\d+)_{re.escape(obs_id)}\b', text)),
                   key=int)
    parts = [p.strip() for p in given.split(';')] if given else []
    if len(parts) < len(names):
        raise PEtabError(f'{where}: {kind}Parameters gives {len(parts)} values, '
                         f'the formula needs {len(names)}')
    return {f'{kind}Parameter{n}_{obs_id}': parts[int(n) - 1] for n in names}


def petab_to_problem(path, *, condition=None, eps=None, sigmas=None, fix=()):
    """Return ``(model, rows, notes)`` for one PEtab simulation condition.

    ``rows`` are ``(t, observable, y, noise)`` exact rationals for a Twindex
    data CSV with a per-row noise column. Give exactly one of ``eps`` (a bound in
    transformed units) or ``sigmas`` (a multiple of the PEtab noise standard
    deviation at nominal parameter values). ``fix`` names estimated parameters to
    hold at their nominal values instead (e.g. a Hill exponent).
    """
    import yaml

    if (eps is None) == (sigmas is None):
        raise PEtabError('give exactly one of eps (a noise bound) or sigmas (a multiple of '
                         "the problem's noise standard deviation)")
    eps = None if eps is None else Fraction(str(eps))
    sigmas = None if sigmas is None else Fraction(str(sigmas))
    if (eps is not None and eps <= 0) or (sigmas is not None and sigmas <= 0):
        raise PEtabError('the noise bound must be positive')
    path = Path(path)
    spec = yaml.safe_load(path.read_text())
    if str(spec.get('format_version', '1')).split('.')[0] != '1':
        raise PEtabError(f'PEtab format {spec.get("format_version")} is not supported '
                         '(PEtab v1 only)')
    base = path.parent
    problem = spec['problems'][0]
    if len(spec['problems']) > 1:
        raise PEtabError('multi-problem PEtab files are not supported')
    sbml_files = _files(problem, 'sbml_files', base)
    if len(sbml_files) != 1:
        raise PEtabError('exactly one SBML model is supported')
    param_file = spec['parameter_file']
    params = {r['parameterId']: r for f in ([param_file] if isinstance(param_file, str)
                                            else param_file) for r in _table(base / f)}
    conditions = {r['conditionId']: r for f in _files(problem, 'condition_files', base)
                  for r in _table(f)}
    observables = {r['observableId']: r for f in _files(problem, 'observable_files', base)
                   for r in _table(f)}
    measurements = [r for f in _files(problem, 'measurement_files', base) for r in _table(f)]

    used = sorted({m['simulationConditionId'] for m in measurements})
    if condition is None:
        if len(used) != 1:
            raise PEtabError('the problem has several conditions; choose one with '
                             f'--condition ({", ".join(used)})')
        condition = used[0]
    if condition not in conditions:
        raise PEtabError(f'unknown condition {condition!r} (conditions: '
                         f'{", ".join(conditions)})')
    rows_in = [m for m in measurements if m['simulationConditionId'] == condition]
    if not rows_in:
        raise PEtabError(f'condition {condition!r} has no measurements')
    if any(m.get('preequilibrationConditionId') for m in rows_in):
        raise PEtabError('pre-equilibration is not supported')

    fix = set(fix)
    unknown = fix - set(params)
    if unknown:
        raise PEtabError(f'--fix: not PEtab parameters: {", ".join(sorted(unknown))}')

    def estimated(pid):
        return (pid in params and params[pid].get('estimate', '0') == '1'
                and pid not in fix)

    def nominal(pid):
        value = _number(params[pid].get('nominalValue', ''))
        if value is None:
            raise PEtabError(f'parameter {pid!r} has no numeric nominal value')
        return value

    def resolve(text, where):
        """A table entry: a number, or a parameter id fixed at its nominal value."""
        value = _number(text)
        if value is not None:
            return value
        if text in params and not estimated(text):
            return nominal(text)
        raise PEtabError(f'{where}: {text!r} must be a number or a fixed parameter')

    import libsbml
    model_sbml = libsbml.readSBMLFromFile(str(sbml_files[0])).getModel()
    if model_sbml is None:
        raise PEtabError(f'{sbml_files[0]}: no SBML model')
    sbml_params = {p.getId() for p in model_sbml.getListOfParameters()}
    sbml_species = {s.getId() for s in model_sbml.getListOfSpecies()}

    values, rename, free = {}, {}, []
    for column, entry in conditions[condition].items():
        if column in ('conditionId', 'conditionName') or entry == '':
            continue
        if column not in sbml_params and column not in sbml_species:
            raise PEtabError(f'condition column {column!r} is not an SBML parameter or species '
                             '(compartment and other overrides are not supported)')
        if estimated(entry):
            if column in sbml_params:
                rename[column] = entry
                free.append(column)
            else:
                values[column] = entry
                free.append(entry)
        else:
            values[column] = str(resolve(entry, f'condition {condition}, {column}'))
    for pid in params:
        if pid in sbml_params and pid not in values and pid not in rename:
            if estimated(pid):
                free.append(pid)
            else:
                values[pid] = str(nominal(pid))
    try:
        model, notes = sbml_to_model(sbml_files[0], params=free, observe=[],
                                     values=values, rename=rename)
    except SBMLError as error:
        raise PEtabError(f'SBML model: {error}') from error

    stale = ('Prior ranges were GUESSED', 'No prior guessed', 'Fixed at their SBML values')
    notes = [n for n in notes if not n.startswith(stale)]
    fixed_here = sorted(k for k in values if k in sbml_params)
    if fixed_here:
        notes.append('Fixed by the PEtab tables (nominal or condition values): '
                     + ', '.join(fixed_here) + '.')
    names = [rename.get(p, p) for p in free]
    prior = {}
    for name in names:
        row = params[name]
        lo, hi = _number(row.get('lowerBound', '')), _number(row.get('upperBound', ''))
        if lo is None or hi is None or not lo < hi:
            raise PEtabError(f'parameter {name!r} needs numeric bounds lowerBound < upperBound')
        prior[name] = [str(lo), str(hi)]
    model['prior'] = prior
    # PEtab nominal values of estimated parameters are usually the published
    # fit: the best place to start the search (clipped into the bounds).
    estimate = {}
    for name in names:
        value = _number(params[name].get('nominalValue', ''))
        if value is not None:
            lo, hi = (Fraction(e) for e in prior[name])
            estimate[name] = str(min(max(value, lo), hi))
    if len(estimate) == len(names) and names:
        model['estimate'] = estimate
    broad = [n for n, (lo, hi) in prior.items()
             if Fraction(lo) > 0 and Fraction(hi) / Fraction(lo) >= 10**6]
    if broad:
        notes.append(f'Very wide PEtab bounds for {", ".join(broad)} (six or more decades) are '
                     'often placeholders. Extreme values make the model stiff and the search '
                     'slow; narrow them with --box NAME=LO,HI to a range you can defend.')

    fixed_values = {p: str(nominal(p)) for p in params if not estimated(p)}
    # Observables may name SBML assignment-rule variables (e.g. a total over
    # several species); expand them as the SBML importer does for rates. Their
    # stored values are initial values only, never constants to substitute.
    rules = {r.getVariable(): _power_syntax(libsbml.formulaToL3String(r.getMath()))
             for r in model_sbml.getListOfRules() if r.isAssignment()}
    sbml_fixed = {p.getId(): str(Fraction(repr(p.getValue())))
                  for p in model_sbml.getListOfParameters()
                  if p.isSetValue() and p.getId() not in free and p.getId() not in values
                  and p.getId() not in rules}
    known = {**sbml_fixed, **{k: v for k, v in values.items() if _number(v) is not None},
             **fixed_values}
    states = set(model['states'])

    model['observables'] = {}
    rows, transforms, noise_estimated, observable_params = [], {}, set(), set()
    for i, m in enumerate(rows_in):
        where = f'measurement row {i + 1}'
        obs_id = m['observableId']
        if obs_id not in observables:
            raise PEtabError(f'{where}: unknown observable {obs_id!r}')
        obs = observables[obs_id]
        t = _number(m['time'])
        y = _number(m['measurement'])
        if t is None or t < 0 or y is None:
            raise PEtabError(f'{where}: time and measurement must be finite numbers '
                             '(steady-state times "inf" are not supported)')
        formula = _expand_rules(_power_syntax(obs['observableFormula']), rules, obs_id)
        local = _placeholders(formula, 'observable', obs_id,
                              m.get('observableParameters', ''), where)
        # Estimated observable parameters (offsets) stay symbolic; they become
        # constant states below.
        local = {k: (v if estimated(v) else str(resolve(v, where))) for k, v in local.items()}
        observable_params.update(v for v in local.values() if estimated(v))
        observable_params.update(q for q in params if estimated(q) and q not in free
                                 and re.search(rf'\b{re.escape(q)}\b', formula))
        expr = _substitute(_substitute(formula, local), {k: v for k, v in known.items()
                                                         if k not in states})
        expr = _substitute(expr, {old: new for old, new in rename.items()}) if rename else expr
        if model['observables'].setdefault(obs_id, expr) != expr:
            raise PEtabError(f'{obs_id!r}: observable parameters differ between measurements, '
                             'which a single Twindex observable cannot express')
        transform = obs.get('observableTransformation') or 'lin'
        if transform not in ('lin', 'log', 'log10'):
            raise PEtabError(f'{obs_id!r}: unsupported transformation {transform!r}')
        transforms[obs_id] = transform
        if eps is not None:
            bound = eps
        else:
            noise = _expand_rules(_power_syntax(obs.get('noiseFormula', '')), rules, obs_id)
            local = _placeholders(noise, 'noise', obs_id, m.get('noiseParameters', ''), where)
            noise_estimated.update(v for v in local.values() if estimated(v))
            noise_estimated.update(q for q in params if estimated(q) and re.search(
                rf'\b{re.escape(q)}\b', noise))
            local = {k: str(resolve(v, where) if not estimated(v) else nominal(v))
                     for k, v in local.items()}
            text = _substitute(_substitute(noise, local), {
                **known, **{p: str(nominal(p)) for p in params if estimated(p)}})
            from .mpoly import evaluate_rational
            try:
                sigma = evaluate_rational(text, {})
            except ValueError as error:
                raise PEtabError(f'{where}: noise formula {noise!r} is not a rational '
                                 f'expression of parameters ({error})') from error
            if sigma <= 0:
                raise PEtabError(f'{where}: noise standard deviation must be positive')
            bound = sigmas * sigma
        if transform == 'lin':
            rows.append((t, obs_id, y, bound))
            continue
        if y <= 0:
            raise PEtabError(f'{where}: a {transform} observable needs a positive measurement')
        if bound > 10:
            raise PEtabError(f'{where}: a noise bound of {float(bound):.3g} {transform} units '
                             '(more than ten decades) is not meaningful; the noise parameter\'s '
                             'nominal value may be a placeholder. Give --eps instead.')
        radix = 10 if transform == 'log10' else math.e
        lo, hi = y * _power(radix, -bound, up=False), y * _power(radix, bound, up=True)
        rows.append((t, obs_id, (lo + hi) / 2, (hi - lo) / 2))

    if observable_params:
        # An estimated observable parameter q (an offset) becomes a free model
        # parameter plus a constant state q_value (q_value' = 0, q_value(0) = q),
        # so the observable stays affine in the states. A scale factor
        # multiplying a state is not affine and is refused below.
        taken = set(model['states']) | set(model['params'])
        constant = {}
        for q in sorted(observable_params):
            lo = _number(params[q].get('lowerBound', ''))
            hi = _number(params[q].get('upperBound', ''))
            if lo is None or hi is None or not lo < hi:
                raise PEtabError(f'parameter {q!r} needs numeric bounds lowerBound < upperBound')
            state = f'{q}_value'
            while state in taken:
                state += '_'
            taken.add(state)
            constant[q] = state
            model['params'].append(q)
            model['prior'][q] = [str(lo), str(hi)]
            if 'estimate' in model:
                model['estimate'][q] = str(min(max(nominal(q), lo), hi))
            model['states'].append(state)
            model['rhs'].append('0')
            model['initial'].append(q)
        model['observables'] = {k: _substitute(v, constant)
                                for k, v in model['observables'].items()}
        notes.append('Estimated observable parameters ' + ', '.join(sorted(constant)) +
                     ' became free parameters, each carried by a constant state.')

    from .model import ProblemError
    from .ode import ODEModel
    try:
        ODEModel(model['states'], model['params'], model['rhs'], model['initial'],
                 observables=model['observables'])
    except (ProblemError, ValueError) as error:
        hint = (' (an estimated scale factor multiplies a state; fix it with --fix '
                'to import)' if observable_params and 'affine' in str(error) else '')
        raise PEtabError(f'the imported model is outside what Twindex certifies: {error}{hint}'
                         ) from error

    notes.insert(0, f'Condition {condition}: {len(rows)} measurements; free parameters '
                 f'{", ".join(names) or "none"} with PEtab bounds as the prior.')
    if eps is not None:
        notes.append(f'Noise bound: every measurement within +-{eps} '
                     '(in transformed units for log observables).')
    else:
        notes.append(f'Noise bound: {sigmas} x the PEtab noise standard deviation at nominal '
                     'values. A standard deviation is not a hard bound: choose the multiple '
                     'you are willing to defend.')
        if noise_estimated:
            def round_power(v):
                return v > 0 and float(v) == 10.0 ** round(math.log10(float(v)))
            suspect = sorted(q for q in noise_estimated if round_power(nominal(q)))
            if suspect:
                listed = ', '.join(f'{q} = {nominal(q)}' for q in suspect)
                notes.append(f'WARNING: the noise uses estimated PEtab parameters whose '
                             f'nominal values look like placeholders ({listed}), not fitted '
                             'standard deviations. The bound may be meaningless: check it '
                             'against the data, or give --eps.')
            else:
                notes.append('The noise uses estimated PEtab parameters at their nominal '
                             'values (' + ', '.join(sorted(noise_estimated)) + '); check '
                             'that these are the fitted values.')
    logs = sorted(o for o, tr in transforms.items() if tr != 'lin')
    if logs:
        notes.append(f'Log-scale observables ({", ".join(logs)}): each bound was turned into '
                     'a linear interval, rounded outward; the CSV stores its centre and '
                     'half-width.')
    return model, rows, notes
