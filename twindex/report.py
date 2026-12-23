"""Untrusted, certificate-first evidence reports across the supported backends."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from . import __version__
from .certificate import parse_certificate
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
        from .measurement import observable_value
        values = [[observable_value(p.model, q, name, t) for t, name, _ in p.measurements]
                  for _, q in ws]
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
                          ('epsilon', [problem.bound(i) if hasattr(problem, 'bound')
                                       else problem.epsilon
                                       for i in range(len(data))])]:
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
    from .certificate_files import read_certificate_file
    cert = read_certificate_file(source) if isinstance(source, (str, Path)) else source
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
             '**No U claimed** (no upper bound on the uncertainty). A small lower bound '
             'or a failed search proves nothing about uniqueness.', '']
    lines[4:4] = _plain_summary(cert, replay)
    if isinstance(cert, dict) and cert.get('kind') in ('box_ode', 'paving_ode'):
        lines = [line for line in lines if not line.startswith('**No U claimed')]
        if replay.verdict is Verdict.VALID and cert['kind'] == 'paving_ode':
            lines += [f'**Certified U = {replay.details["upper"]}.**', '',
                      f'Target outer hull: {replay.details["hull"]}.',
                      f'Compatible set proved empty: {replay.details["empty"]}.', '']
        lines += ['Polynomial ODE; exact initial data; affine observables; '
                  'componentwise bounded noise. Uniform weighted tubes cover every '
                  'parameter in each excluded box.', '',
                  'No lower bound is supplied by this certificate. An outer hull does '
                  'not establish nonemptiness or structural identifiability.', '',
                  'Exact problem:', '', '```json',
                  json.dumps(cert.get('problem', {}), indent=2), '```']
        (output / 'report.md').write_text('\n'.join(lines) + '\n')
        return replay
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
              ('Each measurement has its own absolute noise bound (the Noise column '
               'under Observations).' if getattr(problem, 'noise', None) is not None else
               f'Absolute noise bound for every measurement: '
               f'{format_rational(problem.epsilon)}.'), '',
              f'Target: {target} (index {problem.target}). Prior: `{prior}`.', '',
              'Model and initial/boundary data (exact input):', '', '```json',
              json.dumps(cert['problem'].get('model', {'model': 'V1_MODEL'}), indent=2),
              '```', '']
    if replay.verdict is Verdict.VALID and cert['kind'].startswith('pair'):
        lines += [f'**Certified L = {cert["claim"]["gap"]}.** '
                  'The target diameter is at least this exact checked gap.', '']
    else:
        lines += ['No certified pair lower bound is reported.', '']
    noise = getattr(problem, 'noise', None)
    if noise is not None and len(noise) == len(data):
        lines += ['## Observations', '', '| Location / observable | Value | ± Noise | Exact data |',
                  '| --- | --- | --- | --- |']
        lines += [f'| {loc.replace("|", " / ")} | {float(y):.6g} | {float(e):.3g} | '
                  f'{format_rational(y)} |'
                  for loc, y, e in zip(locations, data, noise, strict=True)]
    else:
        lines += ['## Observations', '', '| Location / observable | Value | Exact data |',
                  '| --- | --- | --- |']
        lines += [f'| {loc.replace("|", " / ")} | {float(y):.6g} | {format_rational(y)} |'
                  for loc, y in zip(locations, data, strict=True)]
    lines += ['', '![Observations and candidate samples](observations.png)', '',
              'Curves and samples are candidate polynomial values. '
              'Data bars show the applicable absolute noise bounds. '
              'Candidate error bands or bars are certified only '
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
    _plot(output / 'observations.png', data, problem.epsilon, values, replay, overlays,
          problem=problem, witnesses=ws, kind=cert['kind'], target=target, audit=audit)
    (output / 'report.md').write_text('\n'.join(lines) + '\n')
    return replay


def _plot(path, data, epsilon, values, replay, overlays, *,
          problem, witnesses, kind, target, audit):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    if kind.endswith('_ode'):
        return _plot_ode(path, problem, witnesses, replay, overlays, target, audit)
    fig = Figure(figsize=(9, 4.5), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    # Heat observations are grouped by spatial position, with physical time on x.
    if kind.endswith('_heat'):
        groups = {}
        for i, (x, _t) in enumerate(problem.sensors):
            groups.setdefault(x, []).append(i)
        fig.clear()
        axes = fig.subplots(len(groups), 1, squeeze=False)[:, 0]
        for ax, (position, indices) in zip(axes, groups.items(), strict=True):
            indices.sort(key=lambda i: problem.sensors[i][1])
            times = [float(problem.sensors[i][1]) for i in indices]
            ax.errorbar(times, [float(data[i]) for i in indices], yerr=float(epsilon),
                        fmt='ko', capsize=3, label='Data ± noise bound')
            reports = replay.details.get('witnesses', [replay.to_dict()] * len(witnesses))
            for j, row in enumerate(values):
                ax.plot(times, [float(row[i]) for i in indices], 'x', label=f'Candidate {j+1}')
                detail = reports[j]
                errors = detail.get('details', {}).get('sensors', [])
                if detail.get('verdict') == 'VALID' and len(errors) == len(data):
                    bounds = [float(parse_rational(errors[i]['error_bound'])) for i in indices]
                    ax.errorbar(times, [float(row[i]) for i in indices], yerr=bounds, fmt='none')
                if j < len(overlays) and overlays[j] is not None:
                    ax.plot(times, [overlays[j][i] for i in indices], '.',
                            label=f'Numerical forward {j+1}')
            ax.set(xlabel='Time t', ylabel=f'u(x={position}, t)')
            ax.legend(fontsize=7)
        fig.set_size_inches(9, max(4.5, 2.8 * len(groups)))
        fig.suptitle(f'Twindex exact replay: {replay.verdict.value}; No U claimed')
        fig.savefig(path, dpi=150)
        return
    x = ([float(v) for v in problem.sensors] if kind in ('witness', 'pair')
         else list(range(1, len(data) + 1)))
    ax.errorbar(x, [float(y) for y in data], yerr=float(epsilon), fmt='ko',
                capsize=3, label='Data ± noise bound')
    reports = replay.details.get('witnesses', [replay.to_dict()] * len(witnesses))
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
    ax.set(xlabel=('Position x' if kind in ('witness', 'pair')
                   else 'Observation index (locations in report)'), ylabel='Observable value',
           title=f'Twindex exact replay: {replay.verdict.value}; no U claimed')
    ax.legend(fontsize=8)
    fig.savefig(path, dpi=150)


def _observable_curve(model, cand, name, detail, per_segment=40):
    """Float samples of an observable (and its proved error band) along a candidate.

    For plots only. Each segment is sampled at ``per_segment + 1`` points.
    """
    import numpy as np

    obs = model.observable(name)
    users = list(model.user_states)
    index = [users.index(n) for n in obs.names]
    terms = [(e, float(c)) for e, c in obs.terms.items()]
    weight = sum((abs(c) * float(cand.scales[e.index(1)]) for e, c in terms if any(e)), 0.)
    tau = np.linspace(0., 1., per_segment + 1)
    grid, vals, bounds = [], [], []
    for k, (a, b) in enumerate(zip(cand.breaks[:-1], cand.breaks[1:], strict=True)):
        fa, h = float(a), float(b - a)
        states = {}
        for i in set(index):
            coeffs = [float(c) for c in cand.pieces[k][i].coeffs]
            states[i] = np.polyval(coeffs[::-1], tau) if coeffs else np.zeros_like(tau)
        v = np.zeros_like(tau)
        for e, c in terms:
            term = np.full_like(tau, c)
            for pos, power in enumerate(e):
                if power:
                    term = term * states[index[pos]] ** power
            v = v + term
        grid.extend(fa + h * tau)
        vals.extend(v)
        if detail is not None and cand.frame is not None:
            bounds.extend(np.full_like(tau, sum(abs(c) * float(cand.radius[e.index(1)])
                                                for e, c in terms if any(e))))
        elif detail is not None and cand.envelope is not None:
            bounds.extend(sum(abs(c) * np.polyval([float(x) for x in reversed(
                cand.envelope[k][e.index(1)].coeffs)], tau) for e, c in terms if any(e)))
        elif detail is not None:
            row = detail['details']['segments'][k]
            entry, rho, mu = (float(parse_rational(row[key]))
                              for key in ('entry_error', 'rho', 'mu'))
            s = h * tau
            err = entry / (1 - mu * s) + rho * s / (1 - max(mu, 0.) * s)
            bounds.extend(weight * err)
    return grid, vals, (bounds if detail is not None else None)


def _plot_ode(path, problem, witnesses, replay, overlays, target, audit):

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle


    names = list(dict.fromkeys(name for _, name, _ in problem.measurements))
    plane = len(problem.box) >= 2
    rows = len(names) + 1 + int(plane)
    fig = Figure(figsize=(10, max(4.8, 3 * rows)), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(rows, 1, squeeze=False)[:, 0]
    reports = replay.details.get('witnesses', [replay.to_dict()] * len(witnesses))
    for ax, name in zip(axes[:len(names)], names, strict=True):
        indices = [i for i, (_, n, _) in enumerate(problem.measurements) if n == name]
        times = [float(problem.measurements[i][0]) for i in indices]
        ax.errorbar(times, [float(problem.measurements[i][2]) for i in indices],
                    yerr=[float(problem.bound(i)) for i in indices],
                    fmt='ko', capsize=3, label='Data ± noise bound')
        for j, ((theta, cand), detail) in enumerate(zip(witnesses, reports, strict=True)):
            # Include every break and sample each polynomial separately. No integration.
            # Display only: floats suffice (exact evaluation took minutes on long meshes).
            grid, vals, bounds = _observable_curve(
                problem.model, cand, name, detail if detail['verdict'] == 'VALID' else None)
            color = f'C{j}'
            ax.plot(grid, vals, color=color,
                    label=f'Twin {j+1}: {target} = {float(theta[problem.target]):.4g}')
            if bounds is not None:
                ax.fill_between(grid,
                                [v-e for v, e in zip(vals, bounds, strict=True)],
                                [v+e for v, e in zip(vals, bounds, strict=True)],
                                color=color, alpha=.18, label=f'Twin {j+1}: proved error band')
            if j < len(overlays) and overlays[j] is not None:
                ax.plot(times, [overlays[j][i] for i in indices], '.', color=color,
                        label=f'Numerical forward {j+1}')
        ax.set(xlabel='Time t', ylabel=name)
        ax.legend(fontsize=7)
    _misfit_panel(axes[len(names)], problem, witnesses, reports)
    if plane:
        ax = axes[-1]
        k = problem.target
        j = next(j for j in range(len(problem.box)) if j != k)
        for i, (theta, _) in enumerate(witnesses):
            ax.plot(float(theta[k]), float(theta[j]), 'o', color=f'C{i}', label=f'Twin {i+1}')
        if len(witnesses) == 2:
            a, b = [th for th, _ in witnesses]
            ax.plot([float(a[k]), float(b[k])], [float(a[j]), float(b[j])], 'k:')
            gap = abs(a[k] - b[k])
            ax.set_title(f'The twins differ by {float(gap):.4g} in {target} '
                         f'(exact: {format_rational(gap)})', fontsize=9)
        if audit is not None:
            points = [audit['local']['reference']]
            for row in audit.get('parameters', []):
                points += [row[end]['theta'] for end in ('low', 'high') if row.get(end)]
            ax.scatter([p[k] for p in points], [p[j] for p in points], marker='x',
                       color='gray', label='Other good numerical fits (not proved)')
        (ka, kb), (ja, jb) = problem.box[k], problem.box[j]
        ax.add_patch(Rectangle((float(ka), float(ja)), float(kb - ka), float(jb - ja),
                               fill=False, ls='--', color='gray', label='Prior box'))
        for axis, (lo, hi) in (('x', (ka, kb)), ('y', (ja, jb))):
            if lo > 0 and hi / lo >= 50:  # values spanning decades read better on a log axis
                getattr(ax, f'set_{axis}scale')('log')
        ax.set(xlabel=problem.model.params[k], ylabel=problem.model.params[j])
        ax.legend(fontsize=7)
    if replay.verdict is Verdict.VALID:
        params = ' and '.join(f'{target} = {float(th[problem.target]):.4g}' for th, _ in witnesses)
        title = (f'{params} both fit every measurement (proved)' if len(witnesses) == 2
                 else f'{params} fits every measurement (proved)')
        note = (f'So the data cannot pin down {target}. This is a lower bound on its '
                'uncertainty, not an upper bound.' if len(witnesses) == 2 else
                'One fit proves nothing about uniqueness.')
    else:
        title = f'Exact replay: {replay.verdict.value}'
        note = 'Nothing is proved by this figure.'
    fig.suptitle(f'{title}\n{note}', fontsize=11)
    fig.savefig(path, dpi=150)


def _misfit_panel(ax, problem, witnesses, reports):
    """Each twin's misfit at every measurement, in units of that measurement's noise bound.

    A point whose proved error bar stays inside the grey band [-1, 1] fits that
    measurement. The plotted values are floats for display only.
    """
    from .measurement import observable_error, observable_value

    count = len(problem.measurements)
    ax.axhspan(-1, 1, color='0.85', label='Within the noise bound')
    for j, ((_, cand), detail) in enumerate(zip(witnesses, reports, strict=True)):
        xs, ys, errs = [], [], []
        for i, (t, name, y) in enumerate(problem.measurements):
            bound = problem.bound(i)
            xs.append(i + (j - (len(witnesses) - 1) / 2) * 0.15)
            ys.append(float((observable_value(problem.model, cand, name, t) - y) / bound))
            errs.append(float(observable_error(problem.model, cand, name, t, detail) / bound)
                        if detail['verdict'] == 'VALID' else 0.0)
        ax.errorbar(xs, ys, yerr=errs, fmt='o', color=f'C{j}', capsize=3,
                    label=f'Twin {j+1} misfit ± proved error')
    labels = [f'{name}\nt={float(t):.3g}' for t, name, _ in problem.measurements]
    if count <= 12:
        ax.set_xticks(range(count), labels, fontsize=7)
    else:                                   # too many to label: index them instead
        ax.set_xlabel('measurement number')
    ax.set(ylabel='misfit / noise bound',
           title='Both twins stay inside the grey band at every measurement'
           if len(witnesses) == 2 and all(d['verdict'] == 'VALID' for d in reports)
           else 'Misfit at each measurement')
    ax.title.set_fontsize(9)
    ax.legend(fontsize=7)


def _plain_summary(cert, replay):
    """A few sentences, without notation, saying what a VALID ODE certificate shows."""
    if not isinstance(cert, dict) or replay.verdict is not Verdict.VALID:
        return ['**In plain words:** the exact checker did not accept this certificate, '
                'so this report proves nothing.', ''] if replay.verdict is Verdict.INVALID \
            else []
    if cert.get('kind') not in ('pair_ode', 'witness_ode'):
        return []
    try:
        params = cert['problem']['model']['params']
        target = params[int(cert['problem']['target'])]
        values = [float(Fraction(w['theta'][int(cert['problem']['target'])]))
                  for w in cert['witnesses']]
    except (KeyError, IndexError, TypeError, ValueError):
        return []
    if cert['kind'] == 'pair_ode' and len(values) == 2:
        gap = abs(values[0] - values[1])
        return [f'**In plain words:** two parameter sets, one with {target} = {values[0]:.4g} '
                f'and one with {target} = {values[1]:.4g}, both reproduce every measurement '
                'within its noise bound, and the exact checker verified this. So no method '
                f'can determine {target} from these data to better than ±{gap / 2:.4g} in the '
                f'worst case. This says {target} is *at least* this uncertain; it does not '
                'say how uncertain it actually is.', '']
    return [f'**In plain words:** one parameter set ({target} = {values[0]:.4g}) provably '
            'reproduces every measurement within its noise bound. One fit says nothing '
            f'about whether other values of {target} also fit.', '']
