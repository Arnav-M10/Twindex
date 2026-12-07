"""Profile likelihood next to every certified real-data twin pair.

For each certificate in studies/results/real_data_runs/, the problem (model,
data, noise bounds b_i, parameter box) and the two twins are read from the
certificate itself. The statistical analysis a modeller would run on the same
problem:

* Gaussian noise with standard deviation sigma_i = b_i / m, where the certified
  bound b_i is m sigma (m = 2, or 3 where the study used 3 sigma), either known
  (``known``) or with one common unknown scale factor (``scaled``: s * b_i / m);
* every parameter free within the certificate's box (log scale when positive);
* maximum likelihood by multistart L-BFGS-B, then the profile of the target by
  continuation from the optimum in both directions (the usual procedure);
* 95% likelihood-ratio interval: rise of at most chi2(1, 0.95)/2 = 1.92.

Each twin's own negative log-likelihood is computed exactly where the profile
was evaluated (its target value is on the grid). Two things are recorded:

* ``outside_ci``: a twin fits every measurement within its bound, yet lies
  outside the 95% interval (the two methods answer different questions);
* ``profile_missed``: the twin has a lower negative log-likelihood than the
  profile at the same target value, so the optimiser missed better fits.

Numerical evidence only: float ODE solves and local optimisers; nothing here is
certified. Run: PYTHONPATH=. python studies/profile_all.py [case ...]
Writes studies/results/profile_all.json.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs'
OUT = ROOT / 'studies/results/profile_all.json'
THRESHOLD = 1.920729410347062  # chi2.ppf(0.95, 1) / 2
FAILED = 1e12
# How many standard deviations the certified bound is (PEtab --sigmas); the
# +-eps cases (BOD, theophylline, lynx, HIV) are read as 2 sigma.
SIGMAS = {'sphingolipid_armistead': 3}


def cases():
    for cert in sorted(RUNS.glob('**/certificate.json')):
        name = str(cert.parent.relative_to(RUNS))
        obj = json.loads(cert.read_text())
        if obj.get('kind') == 'pair_ode':
            yield name, obj


def setup(obj, m=2):
    from twindex.ode import parse_certificate_ode
    from twindex.solver_ode import _fast_forward
    _, problem, witnesses, _ = parse_certificate_ode(obj)
    forward = _fast_forward(problem, 'LSODA')
    y = np.array([float(m[2]) for m in problem.measurements])
    b = np.array([float(problem.bound(i)) for i in range(len(y))]) * (2 / m)
    box = [(float(lo), float(hi)) for lo, hi in problem.box]
    log = [lo > 0 for lo, _ in box]
    twins = [[float(v) for v in theta] for theta, _ in witnesses]
    return problem, forward, y, b, box, log, twins


def to_z(theta, log):
    return [math.log10(v) if lg else v for v, lg in zip(theta, log, strict=True)]


def from_z(z, log):
    return [10 ** v if lg else v for v, lg in zip(z, log, strict=True)]


def nll(forward, y, b, theta, scaled):
    """Gaussian negative log-likelihood; sigma = b/2, or s*b/2 with s at its optimum."""
    try:
        r = (y - forward(theta)) / (b / 2)
    except (RuntimeError, ArithmeticError, ValueError):
        return FAILED
    if not np.all(np.isfinite(r)):
        return FAILED
    q, n = float(r @ r), len(y)
    base = float(np.sum(np.log(b / 2))) + 0.5 * n * math.log(2 * math.pi)
    if not scaled:
        return base + 0.5 * q
    s2 = max(q / n, 1e-300)               # profile out the common scale exactly
    return base + 0.5 * n * math.log(s2) + 0.5 * n


def fit(forward, y, b, zbox, log, starts, scaled, fixed=None):
    """Minimise over the free coordinates; ``fixed`` = (index, z value)."""
    free = [i for i in range(len(zbox)) if fixed is None or i != fixed[0]]

    def full(zf):
        z = [0.] * len(zbox)
        for i, v in zip(free, zf, strict=True):
            z[i] = v
        if fixed is not None:
            z[fixed[0]] = fixed[1]
        return z

    def f(zf):
        return nll(forward, y, b, from_z(full(zf), log), scaled)
    best = None
    for z0 in starts:
        x0 = [min(max(z0[i], zbox[i][0]), zbox[i][1]) for i in free]
        if not free:
            res_fun, res_x = f([]), []
        else:
            res = minimize(f, x0, method='L-BFGS-B', bounds=[zbox[i] for i in free],
                           options={'maxiter': 300})
            res_fun, res_x = float(res.fun), list(res.x)
        if best is None or res_fun < best[0]:
            best = (res_fun, full(res_x))
    return best


def profile_case(obj, scaled, grid_size=31, random_starts=20, seed=0, m=2):
    problem, forward, y, b, box, log, twins = setup(obj, m)
    k = problem.target
    zbox = [tuple(to_z([lo], [lg])[0] for lo in pair) for pair, lg in zip(box, log, strict=True)]
    rng = np.random.default_rng(seed)
    estimate = obj.get('problem', {}).get('estimate')
    starts = [[rng.uniform(lo, hi) for lo, hi in zbox] for _ in range(random_starts)]
    starts.append([(lo + hi) / 2 for lo, hi in zbox])
    if isinstance(estimate, dict):
        starts.append(to_z([float(estimate.get(p, (lo + hi) / 2)) for p, (lo, hi)
                            in zip(problem.model.params, box, strict=True)], log))
    best, zbest = fit(forward, y, b, zbox, log, starts, scaled)
    lo, hi = zbox[k]
    grid = sorted(set(np.linspace(lo, hi, grid_size).tolist()
                      + [to_z([t[k]], [log[k]])[0] for t in twins] + [zbest[k]]))
    profile = {}
    # Continuation from the optimum outwards, each step warm-started from its neighbour
    # (plus the optimum itself): the standard way profiles are computed.
    centre = min(range(len(grid)), key=lambda j: abs(grid[j] - zbest[k]))
    for order in (range(centre, len(grid)), range(centre, -1, -1)):
        previous = zbest
        for j in order:
            value, z = fit(forward, y, b, zbox, log, [previous, zbest], scaled,
                           fixed=(k, grid[j]))
            if j not in profile or value < profile[j][0]:
                profile[j] = (value, z)
            previous = z
    best = min(best, min(v for v, _ in profile.values()))
    rows = [{'target': from_z([grid[j]], [log[k]])[0], 'delta': profile[j][0] - best}
            for j in sorted(profile)]
    ci = _interval(rows, log[k])
    twin_rows = []
    for t in twins:
        j = grid.index(to_z([t[k]], [log[k]])[0])
        own = nll(forward, y, b, t, scaled) - best
        prof = profile[j][0] - best
        worst = float(np.max(np.abs((y - forward(t)) / (b * m / 2))))
        twin_rows.append({'target': t[k], 'twin_delta': own, 'profile_delta': prof,
                          'outside_ci': own > THRESHOLD and prof > THRESHOLD,
                          'profile_missed': own < prof - 1e-3,
                          'max_misfit_over_bound': worst})
    return {
        'scaled_noise': scaled, 'bound_in_sigmas': m, 'target': problem.model.params[k],
        'parameters': len(box), 'measurements': len(y),
        'box': list(box[k]), 'mle_target': from_z([zbest[k]], [log[k]])[0],
        'ci95': ci,
        'ci_reaches_box': ci is not None and (ci[0] <= box[k][0] * (1 + 1e-9) or
                                              ci[1] >= box[k][1] * (1 - 1e-9)),
        'twins': twin_rows, 'profile': rows,
    }


def _interval(rows, log):
    """95% interval: the threshold crossings, interpolated linearly (in log if log)."""
    inside = [j for j, r in enumerate(rows) if r['delta'] <= THRESHOLD]
    if not inside:
        return None

    def cross(j_in, j_out):
        a, b = rows[j_in], rows[j_out]
        f = (THRESHOLD - a['delta']) / (b['delta'] - a['delta'])
        if log:
            return 10 ** (math.log10(a['target'])
                          + f * (math.log10(b['target']) - math.log10(a['target'])))
        return a['target'] + f * (b['target'] - a['target'])
    lo, hi = inside[0], inside[-1]
    return [cross(lo, lo - 1) if lo > 0 else rows[0]['target'],
            cross(hi, hi + 1) if hi + 1 < len(rows) else rows[-1]['target']]


def main(names):
    results = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, obj in cases():
        if names and name not in names:
            continue
        start = time.time()
        results[name] = {}
        for scaled in (False, True):
            res = profile_case(obj, scaled, m=SIGMAS.get(name, 2))
            key = 'scaled' if scaled else 'known'
            results[name][key] = res
            print(f"{name} [{key}] {res['target']}: CI95 {res['ci95']} "
                  f"(box {res['box']}); twins " + '; '.join(
                      f"{t['target']:.4g}: twin Δ {t['twin_delta']:.2f}, profile Δ "
                      f"{t['profile_delta']:.2f}{' OUTSIDE-CI' if t['outside_ci'] else ''}"
                      f"{' PROFILE-MISSED' if t['profile_missed'] else ''}"
                      for t in res['twins']), flush=True)
        results[name]['seconds'] = round(time.time() - start, 1)
        OUT.write_text(json.dumps(results, indent=1) + '\n')



LABELS = {
    'theophylline': 'Theophylline, absorption ka',
    'hiv_perelson/c': 'HIV-1, virion clearance c',
    'hiv_perelson/delta': 'HIV-1, infected-cell death δ',
    'lynx_hare_1900_1910': 'Lynx–hare 1900–10, lynx death c',
    'bod': 'BOD, rate θ₂ (±4.6)',
    'bod_eps32': 'BOD, rate θ₂ (±3.2)',
    'carotenoid_bruno': 'Carotenoids, init_b10_1',
    'sphingolipid_armistead': 'Sphingolipids, k00 (3σ)',
    'covid_california': 'COVID-19 CA, R0',
    'covid_new_york': 'COVID-19 NY, R0',
}


def plot(path=ROOT / 'studies/results/profile_vs_twins.png'):
    """Each case: the 95% interval (sigma known) and the two certified twins, / MLE."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    results = json.loads(OUT.read_text())
    names = [n for n in LABELS if n in results]
    fig = Figure(figsize=(8, 0.45 * len(names) + 1.4), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    for row, name in enumerate(reversed(names)):
        res = results[name]['known']
        ref = res['mle_target']
        lo, hi = res['ci95']
        ax.plot([lo / ref, hi / ref], [row, row], color='0.3', lw=6, solid_capstyle='butt',
                label='95% profile-likelihood interval' if row == 0 else None)
        xs = [t['target'] / ref for t in res['twins']]
        ax.plot(xs, [row] * 2, 'o', color='C1', ms=8, zorder=3,
                label='certified twins (each fits every point within its bound)'
                if row == 0 else None)
    ax.set_yticks(range(len(names)), [LABELS[n] for n in reversed(names)])
    ax.set_xscale('log')
    ax.axvline(1, color='0.8', lw=1, zorder=0)
    ax.set_xlabel('parameter value / maximum-likelihood estimate')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=1, fontsize=8, frameon=False)
    fig.savefig(path, dpi=140)


if __name__ == '__main__':
    if sys.argv[1:] == ['--plot']:
        plot()
    else:
        main(sys.argv[1:])
        plot()
