"""Profile likelihood next to every certified real-data twin pair.

For each certificate in studies/results/real_data_runs/, the problem (model,
data, noise bounds b_i, parameter box) and the two twins are read from the
certificate itself. The statistical analysis a modeller would run on the same
problem:

* Gaussian noise with standard deviation sigma_i = b_i / m, where the certified
  bound b_i is m sigma (m = 2, or 3 where the study used 3 sigma), either known
  (``known``) or with one common unknown scale factor (``scaled``: s * b_i / m);
  sensitivity runs use sigma = b / sqrt(3) (uniform errors on the bound) and
  sigma = b; the HIV bound is on log10 counts, so its likelihood is too;
* every parameter free within the certificate's box (log scale when positive);
* maximum likelihood by multistart L-BFGS-B, then the profile of the target by
  continuation from the optimum in both directions (the usual procedure);
* 95% likelihood-ratio interval: rise of at most chi2(1, 0.95)/2 = 1.92, with
  each end located by bisection between grid points (re-fitting at each step).

For each twin, recorded:

* ``twin_rejected``: the likelihood-ratio test of the simple hypothesis
  "the parameters are exactly this twin" rejects it at 95%: the twin's own
  negative log-likelihood exceeds the best found by more than
  chi2(p, 0.95)/2, with p the number of parameters. This is robust to the
  optimiser: a better optimum would only raise it;
* ``outside_ci``: the twin's target value lies outside the computed interval
  (this depends on the profile optimiser having found good fits);
* ``profile_missed``: the twin beats the profile at its own target value, so
  the optimiser missed better fits there.

Numerical evidence only: float ODE solves and local optimisers; nothing here is
certified. Run: PYTHONPATH=. python studies/profile_all.py [case ...]
Writes studies/results/profile_all.json.
"""
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'studies/results/real_data_runs'
OUT = Path(os.environ.get('PROFILE_OUT', ROOT / 'studies/results/profile_all.json'))
THRESHOLD = 1.920729410347062  # chi2.ppf(0.95, 1) / 2


def twin_threshold(p):
    """chi2.ppf(0.95, p) / 2: the 95% likelihood-ratio cut for a whole p-vector."""
    from scipy.stats import chi2
    return float(chi2.ppf(0.95, p) / 2)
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


class Likelihood:
    """Gaussian likelihood for one problem; sigma_i = (bound_i in data units) / divisor.

    ``log10`` cases (HIV) were imported from a bound on log10 counts: the
    certificate stores each datum as the midpoint m and half-width h of
    [10^(l - e), 10^(l + e)]. The likelihood then uses the raw log10 datum
    l = (log10(m - h) + log10(m + h)) / 2 with sigma = e / divisor, as a
    modeller would.
    """

    def __init__(self, forward, y, b, divisor, log10=False):
        self.forward, self.divisor, self.log10 = forward, divisor, log10
        if log10:
            lo, hi = np.log10(y - b), np.log10(y + b)
            self.y, self.b = (lo + hi) / 2, (hi - lo) / 2
        else:
            self.y, self.b = y, b
        self.sigma = self.b / divisor
        self.base = float(np.sum(np.log(self.sigma))) + 0.5 * len(y) * math.log(2 * math.pi)

    def residual(self, theta):
        """(prediction - datum) / bound, in the likelihood's units; None if it fails."""
        try:
            pred = self.forward(theta)
        except (RuntimeError, ArithmeticError, ValueError):
            return None
        if self.log10:
            if not np.all(pred > 0):
                return None
            pred = np.log10(pred)
        r = (pred - self.y) / self.b
        return r if np.all(np.isfinite(r)) else None

    def nll(self, theta, scaled):
        r = self.residual(theta)
        if r is None:
            return FAILED
        z = r * self.divisor
        q, n = float(z @ z), len(z)
        if not scaled:
            return self.base + 0.5 * q
        s2 = max(q / n, 1e-300)               # profile out the common scale exactly
        return self.base + 0.5 * n * math.log(s2) + 0.5 * n


def setup(obj):
    from twindex.ode import parse_certificate_ode
    from twindex.solver_ode import _fast_forward
    _, problem, witnesses, _ = parse_certificate_ode(obj)
    forward = _fast_forward(problem, 'LSODA')
    y = np.array([float(m[2]) for m in problem.measurements])
    b = np.array([float(problem.bound(i)) for i in range(len(y))])
    box = [(float(lo), float(hi)) for lo, hi in problem.box]
    log = [lo > 0 for lo, _ in box]
    twins = [[float(v) for v in theta] for theta, _ in witnesses]
    return problem, forward, y, b, box, log, twins


def to_z(theta, log):
    return [math.log10(v) if lg else v for v, lg in zip(theta, log, strict=True)]


def from_z(z, log):
    return [10 ** v if lg else v for v, lg in zip(z, log, strict=True)]


def fit(lik, zbox, log, starts, scaled, fixed=None):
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
        return lik.nll(from_z(full(zf), log), scaled)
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


def profile_case(obj, scaled, divisor, log10=False, grid_size=31, random_starts=20, seed=0):
    problem, forward, y, b, box, log, twins = setup(obj)
    if divisor == 'sidak':
        # The sigma under which Gaussian errors stay within the bound at every one of
        # the n points with probability 95% (Sidak): the bound as a 95% statement.
        from scipy.stats import norm
        divisor = float(norm.ppf((1 + 0.95 ** (1 / len(y))) / 2))
    lik = Likelihood(forward, y, b, divisor, log10)
    k = problem.target
    zbox = [tuple(to_z([lo], [lg])[0] for lo in pair) for pair, lg in zip(box, log, strict=True)]
    rng = np.random.default_rng(seed)
    estimate = obj.get('problem', {}).get('estimate')
    starts = [[rng.uniform(lo, hi) for lo, hi in zbox] for _ in range(random_starts)]
    starts.append([(lo + hi) / 2 for lo, hi in zbox])
    starts += [to_z(t, log) for t in twins]
    if isinstance(estimate, dict):
        starts.append(to_z([float(estimate.get(p, (lo + hi) / 2)) for p, (lo, hi)
                            in zip(problem.model.params, box, strict=True)], log))
    best, zbest = fit(lik, zbox, log, starts, scaled)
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
            value, z = fit(lik, zbox, log, [previous, zbest], scaled, fixed=(k, grid[j]))
            if j not in profile or value < profile[j][0]:
                profile[j] = (value, z)
            previous = z
    best = min(best, min(v for v, _ in profile.values()))

    def delta_at(zk, warm):
        value, z = fit(lik, zbox, log, [warm, zbest], scaled, fixed=(k, zk))
        return value - best, z

    def crossing(j_in, j_out):
        """Bisect for the threshold crossing between two grid points (in z)."""
        a, b_ = grid[j_in], grid[j_out]
        warm = profile[j_in][1]
        for _ in range(14):
            mid = (a + b_) / 2
            d, z = delta_at(mid, warm)
            if d <= THRESHOLD:
                a, warm = mid, z
            else:
                b_ = mid
        return from_z([(a + b_) / 2], [log[k]])[0]

    keys = sorted(profile)
    inside = [j for j in keys if profile[j][0] - best <= THRESHOLD]
    ci = None
    if inside:
        j_lo, j_hi = inside[0], inside[-1]
        ci = [crossing(j_lo, j_lo - 1) if j_lo > 0 else from_z([grid[0]], [log[k]])[0],
              crossing(j_hi, j_hi + 1) if j_hi + 1 < len(grid)
              else from_z([grid[-1]], [log[k]])[0]]
    rows = [{'target': from_z([grid[j]], [log[k]])[0], 'delta': profile[j][0] - best}
            for j in keys]
    twin_rows = []
    for t in twins:
        j = grid.index(to_z([t[k]], [log[k]])[0])
        own = lik.nll(t, scaled) - best
        prof = profile[j][0] - best
        r = lik.residual(t)
        outside = ci is not None and not (ci[0] <= t[k] <= ci[1])
        twin_rows.append({
            'target': t[k], 'twin_delta': own, 'profile_delta': prof,
            # Robust: a better optimum only raises twin_delta. The twin is a
            # whole parameter vector, so the test has len(box) degrees of freedom.
            'twin_rejected': bool(own > twin_threshold(len(box))),
            'twin_threshold': twin_threshold(len(box)),
            'outside_ci': bool(outside),
            'profile_missed': bool(own < prof - 1e-3),
            'at_box_edge': any(abs(v - lo_) <= 1e-9 * max(1, abs(lo_)) or
                               abs(v - hi_) <= 1e-9 * max(1, abs(hi_))
                               for v, (lo_, hi_) in zip(t, box, strict=True)),
            'max_misfit_over_bound': None if r is None else float(np.max(np.abs(r)))})
    return {
        'scaled_noise': scaled, 'sigma_divisor': divisor, 'log10_likelihood': log10,
        'target': problem.model.params[k],
        'parameters': len(box), 'measurements': len(y),
        'box': list(box[k]), 'mle_target': from_z([zbest[k]], [log[k]])[0],
        'ci95': ci,
        'ci_reaches_box': ci is not None and (ci[0] <= box[k][0] * (1 + 1e-9) or
                                              ci[1] >= box[k][1] * (1 - 1e-9)),
        'twins': twin_rows, 'profile': rows,
    }


# Cases whose bound was given on log10 data (imported with --eps on a log10 scale).
LOG10 = {'hiv_perelson/c', 'hiv_perelson/delta'}


def variants(name):
    """(key, scaled, sigma divisor): main analysis first, then sensitivity to sigma."""
    m = SIGMAS.get(name, 2)
    return [('known', False, m), ('scaled', True, m),
            ('known_sigma_b_over_sqrt3', False, math.sqrt(3)), ('known_sigma_b', False, 1.),
            ('known_sigma_calibrated', False, 'sidak')]


def main(names, only=None):
    results = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, obj in cases():
        if names and name not in names:
            continue
        start = time.time()
        results[name] = results.get(name, {}) if only else {}
        for key, scaled, divisor in variants(name):
            if only and key != only:
                continue
            res = profile_case(obj, scaled, divisor, log10=name in LOG10)
            results[name][key] = res
            print(f"{name} [{key}] {res['target']}: CI95 {res['ci95']} "
                  f"(box {res['box']}); twins " + '; '.join(
                      f"{t['target']:.4g}: twin Δ {t['twin_delta']:.2f}, profile Δ "
                      f"{t['profile_delta']:.2f}{' OUTSIDE-CI' if t['outside_ci'] else ''}"
                      f"{' REJECTED' if t['twin_rejected'] else ''}"
                      f"{' PROFILE-MISSED' if t['profile_missed'] else ''}"
                      for t in res['twins']), flush=True)
        if not only:
            results[name]['seconds'] = round(time.time() - start, 1)
        OUT.write_text(json.dumps(results, indent=1, default=lambda o: o.item()) + '\n')


LABELS = {
    'theophylline': r'Theophylline, $k_a$ (1/h)',
    'hiv_perelson/c': r'HIV-1, clearance $c$ (1/day)',
    'hiv_perelson/delta': r'HIV-1, death rate $\delta$ (1/day)',
    'lynx_hare_1900_1910': r'Lynx--hare, death rate $c$ (1/yr)'.replace('--', '–'),
    'bod': r'BOD $\pm4.6$, $\theta_2$ (1/day)',
    'bod_eps32': r'BOD $\pm3.2$, $\theta_2$ (1/day)',
    'carotenoid_bruno': r'Carotenoids, init_b10_1',
    'sphingolipid_armistead_state': r'Sphingolipids, $k_{00}$',
    'covid_california': r'COVID-19 CA, $R_0$',
    'covid_new_york': r'COVID-19 NY, $R_0$',
}


def _fmt(v):
    return f'{v:.3g}'


def plot(path=ROOT / 'studies/results/profile_vs_twins.png'):
    """Each case on its own prior box, log scale: the 95% interval (sigma = b/2),
    the maximum-likelihood estimate and the two certified twins."""
    import math

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    results = json.loads(OUT.read_text())
    names = [n for n in LABELS if n in results]
    fig = Figure(figsize=(7.4, 0.42 * len(names) + 1.5), layout='constrained')
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    for row, name in enumerate(reversed(names)):
        res = results[name]['known']
        lo_box, hi_box = (float(v) for v in res['box'])
        span = math.log(hi_box / lo_box)

        def x(v, lo_box=lo_box, span=span):
            return math.log(v / lo_box) / span

        ax.barh(row, 1, left=0, height=0.62, color='#eef1f5', edgecolor='#c9d1dc', lw=0.6,
                zorder=0, label='prior box' if row == 0 else None)
        lo, hi = res['ci95']
        ax.plot([x(lo), x(hi)], [row, row], color='0.3', lw=6, solid_capstyle='butt', zorder=1,
                label=r'95% profile-likelihood interval ($\sigma=b/2$)' if row == 0 else None)
        ax.plot(x(res['mle_target']), row, '|', color='white', ms=9, mew=1.6, zorder=2)
        xs = [x(t['target']) for t in res['twins']]
        ax.plot(xs, [row] * 2, 'o', mfc='none', mec='#d9661f', mew=1.8, ms=8, zorder=3,
                label='certified twins (each fits every point within its bound)'
                if row == 0 else None)
        ax.text(-0.01, row, _fmt(lo_box), ha='right', va='center', fontsize=6.5, color='0.45')
        ax.text(1.01, row, _fmt(hi_box), ha='left', va='center', fontsize=6.5, color='0.45')
    ax.set_yticks(range(len(names)), [LABELS[n] for n in reversed(names)], fontsize=8.5)
    ax.tick_params(axis='y', pad=22, length=0)
    ax.set_xlim(-0.005, 1.005)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ['lower edge', '', '', '', 'upper edge'], fontsize=8)
    ax.set_xlabel('position in the prior box (log scale); white tick: maximum-likelihood estimate',
                  fontsize=8.5)
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5,
              frameon=False)
    fig.savefig(path, dpi=300)
    fig.savefig(path.with_suffix('.pdf'))


if __name__ == '__main__':
    if sys.argv[1:] == ['--plot']:
        plot()
    elif sys.argv[1:2] == ['--variant']:
        main(sys.argv[3:], only=sys.argv[2])
    else:
        main(sys.argv[1:])
        plot()
