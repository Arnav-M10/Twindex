"""How often does a 95% profile-likelihood interval contain the truth when the
measurement errors are bounded (or nearly so) but not independent Gaussian, and
how large is the set of parameters compatible with the bound?

Three settings, each with one parameter entering linearly so that it is profiled
out in closed form and every other parameter lives on a fine grid (no optimiser
can miss a fit):

* ``bod``: y = A (1 - exp(-theta2 t)) at the six times of the real BOD data,
  bound 3.2 mg/L, target theta2, A in [1, 60];
* ``bod_n12``: the same model at 12 equally spaced times in [1, 7];
* ``theophylline``: one-compartment oral dosing,
  C = G0 ka / (ka - ke) (exp(-ke t) - exp(-ka t)), at the 11 times of subject 3,
  bound 1 mg/L, target ka, G0 in [5.3, 16] (the certificate's box), (ka, ke) on
  a 2-D grid.

The truth is the least-squares fit to the real data. Errors come from several
models, most within the bound; ``gaussian, untruncated`` is not, so the bound
can be violated and the compatible set can then miss the truth or be empty.
``gaussian, sigma calibrated`` uses sigma = b / z with z the Sidak quantile, so
that every error is within b with probability 0.95: the compatible set is then a
95% joint set for the whole parameter vector. Its like-for-like comparator is
``joint``, the projection of the joint 95% likelihood region; the marginal
intervals answer a different (one-parameter) question.

Intervals for the target (all likelihood-ratio intervals at 95%):

* ``known``: Gaussian, sigma = b / 2 (the true sigma for the calibrated kind);
* ``joint``: as known, projection of the joint region, chi2(p; 0.95) / 2 with p
  the number of fitted parameters (amplitude included);
* ``estimated``: sigma estimated;
* ``F``: sigma estimated, small-sample F correction
  RSS(target) / RSS_min <= 1 + F(1, n - p; 0.95) / (n - p);
* ``drift_term``: as F, with an extra linear-in-time nuisance term a (t - mean t)
  in the model (the standard remedy for drift), F(1, n - p - 1);
* ``ar1``: as F, generalised least squares with AR(1) errors of known
  correlation rho = 0.8 in measurement order (an oracle remedy for correlation).

``compatible set``: the target's extent over all grid parameters (amplitude in
its box) that fit every point within the bound; it contains the truth whenever
every error is within the bound. Numerical study; nothing here is certified.

Run: python studies/coverage.py   (a few minutes; writes studies/results/coverage.json)
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
CHI = 3.841458820694124            # chi2.ppf(0.95, 1)
RHO = 0.8


def f95(dof):
    from scipy.stats import f
    return float(f.ppf(0.95, 1, dof))


def bod_setting(times, name):
    y_real = np.array([8.3, 10.3, 19.0, 16.0, 15.6, 19.8])
    t_real = np.array([1, 2, 3, 4, 5, 7], dtype=float)
    grid = np.geomspace(0.01, 10, 4001)
    return dict(name=name, t=np.asarray(times, float), t_real=t_real, y_real=y_real,
                bound=3.2, amp_box=(1.0, 60.0), p=2, target_name='theta2',
                target_grid=grid, rows_target=np.arange(len(grid)),
                curves=lambda t: 1 - np.exp(-np.outer(grid, t)))


def theophylline_setting():
    t = np.array([0, 0.27, 0.58, 1.02, 2.02, 3.62, 5.08, 7.07, 9, 12.15, 24.17])
    y = np.array([0, 4.4, 6.9, 8.2, 7.8, 7.5, 6.2, 5.3, 4.9, 3.7, 1.05])
    ka = np.geomspace(0.01, 5, 301)
    ke = np.geomspace(0.01, 5, 201)
    KA, KE = np.meshgrid(ka, ke, indexing='ij')
    KA, KE = KA.ravel(), KE.ravel()

    def curves(tt):
        a, e = KA[:, None], KE[:, None]
        diff = a - e
        same = np.abs(diff) < 1e-9
        with np.errstate(divide='ignore', invalid='ignore'):
            g = a / np.where(same, 1, diff) * (np.exp(-e * tt) - np.exp(-a * tt))
        return np.where(same, a * tt * np.exp(-a * tt), g)
    return dict(name='theophylline', t=t, t_real=t, y_real=y, bound=1.0,
                amp_box=(5.3, 16.0), p=3, target_name='ka', target_grid=ka,
                rows_target=np.repeat(np.arange(len(ka)), len(ke)), curves=curves)


def ar1_whitener(n, rho=RHO):
    """W with W Sigma W^T = I for AR(1) correlation rho (Prais-Winsten)."""
    w = np.eye(n)
    w[0, 0] = math.sqrt(1 - rho ** 2)
    for i in range(1, n):
        w[i, i - 1] = -rho
    return w


class Setting:
    def __init__(self, spec):
        self.__dict__.update(spec)
        self.G_real = self.curves(self.t_real)
        self.G = self.curves(self.t)
        self.n = len(self.t)
        self.d = self.t - self.t.mean()
        self.W = ar1_whitener(self.n)
        self.Gw = self.G @ self.W.T
        self.gg = np.sum(self.G * self.G, axis=1)
        self.gd = self.G @ self.d
        self.dd = float(self.d @ self.d)
        self.gwgw = np.sum(self.Gw * self.Gw, axis=1)
        self.ntarget = len(self.target_grid)
        # truth: least-squares fit to the real data on the grid, amplitude in its box
        gy = self.G_real @ self.y_real
        gg = np.sum(self.G_real ** 2, axis=1)
        amp = np.clip(gy / gg, *self.amp_box)
        rss = self.y_real @ self.y_real - 2 * amp * gy + amp ** 2 * gg
        j = int(np.argmin(rss))
        self.truth_amp = float(amp[j])
        self.truth_row = j
        self.truth_target = int(self.rows_target[j])
        self.truth_y = self.truth_amp * self.G[j]
        self.F = f95(self.n - self.p)
        self.F_drift = f95(self.n - self.p - 1)

    def profile(self, rss):
        out = np.full(self.ntarget, np.inf)
        np.minimum.at(out, self.rows_target, rss)
        return out

    # Every likelihood keeps the amplitude in its box (as the certificate does).
    # One bounded coefficient in a convex quadratic: if its unconstrained optimum
    # leaves the box, the constrained optimum has it at the violated bound.

    def _one(self, yy, gy, gg):
        amp = np.clip(gy / gg, *self.amp_box)
        return yy - 2 * amp * gy + amp ** 2 * gg

    def rss_plain(self, y):
        return self._one(y @ y, self.G @ y, self.gg)

    def rss_drift(self, y):
        gy, dy, yy = self.G @ y, float(self.d @ y), float(y @ y)
        det = self.gg * self.dd - self.gd ** 2
        amp = (self.dd * gy - self.gd * dy) / det
        free = yy - (self.dd * gy ** 2 - 2 * self.gd * gy * dy + self.gg * dy ** 2) / det
        a = np.clip(amp, *self.amp_box)
        # amplitude fixed at the bound: fit the drift coefficient alone
        r_y, r_g = yy - 2 * a * gy + a ** 2 * self.gg, dy - a * self.gd
        fixed = r_y - r_g ** 2 / self.dd
        inside = (amp >= self.amp_box[0]) & (amp <= self.amp_box[1])
        return np.where(inside, free, fixed)

    def rss_ar1(self, y):
        yw = self.W @ y
        return self._one(yw @ yw, self.Gw @ yw, self.gwgw)

    def interval(self, prof, ratio_ok):
        ok = ratio_ok(prof)
        vals = self.target_grid[ok]
        return (float(vals.min()), float(vals.max())) if ok.any() else None

    def compatible_extent(self, y):
        b = self.bound
        pos = self.G > 1e-12
        with np.errstate(divide='ignore', invalid='ignore'):
            lo = np.where(pos, (y - b) / np.where(pos, self.G, 1), -np.inf).max(axis=1)
            hi = np.where(pos, (y + b) / np.where(pos, self.G, 1), np.inf).min(axis=1)
        zero_ok = np.all(np.where(pos, True, np.abs(y) <= b * (1 + 1e-12)), axis=1)
        # An error exactly on the bound makes the feasible amplitude interval a single
        # point; a relative tolerance of 1e-12 keeps floating-point rounding of that
        # tie from excluding it.
        top = np.minimum(hi, self.amp_box[1])
        bottom = np.maximum(lo, self.amp_box[0])
        ok = zero_ok & (bottom <= top + 1e-12 * np.maximum(np.abs(top), 1.0))
        if not ok.any():
            return None, False
        idx = np.unique(self.rows_target[ok])
        # Covered = some parameter with the true target value is compatible
        # (the same marginal question the profile intervals answer).
        return (float(self.target_grid[idx.min()]), float(self.target_grid[idx.max()])), \
            bool(np.any(ok & (self.rows_target == self.truth_target)))


def sidak_sigma(s):
    """sigma at which |e_i| <= b holds for all n Gaussian errors with probability 0.95."""
    from scipy.stats import norm
    return s.bound / float(norm.ppf((1 + 0.95 ** (1 / s.n)) / 2))


def known_sigma(kind, s):
    """The sigma the 'sigma known' likelihood uses: b/2, or the true sigma when calibrated."""
    return sidak_sigma(s) if kind == CALIBRATED else s.bound / 2


CALIBRATED = 'gaussian, sigma calibrated (bound holds w.p. 95%)'


def errors(kind, rng, s):
    b, n, t = s.bound, s.n, s.t
    if kind == CALIBRATED:
        return rng.normal(0, sidak_sigma(s), n)
    if kind == 'gaussian, truncated at 2 sigma':
        e = rng.normal(0, b / 2, n)
        while np.any(np.abs(e) > b):
            bad = np.abs(e) > b
            e[bad] = rng.normal(0, b / 2, bad.sum())
        return e
    if kind == 'gaussian, untruncated (bound can fail)':
        return rng.normal(0, b / 2, n)
    if kind == 'uniform on [-b, b]':
        return rng.uniform(-b, b, n)
    if kind == 'constant bias + small noise':
        return np.clip(rng.uniform(-b / 2, b / 2) + rng.normal(0, b / 6, n), -b, b)
    if kind == 'gain error + small noise':
        return np.clip(rng.uniform(-1, 1) * b / 20 * s.truth_y + rng.normal(0, b / 6, n), -b, b)
    if kind.startswith('linear drift'):
        amp = float(kind.split('±')[1].split('b')[0]) * b
        drift = rng.uniform(-amp, amp) * (t - t.mean()) / (t.max() - t.mean())
        return np.clip(drift + rng.normal(0, b / 6, n), -b, b)
    if kind.startswith('drift from zero'):             # no error at t = 0, largest at the end
        amp = float(kind.split('±')[1].split('b')[0]) * b
        drift = rng.uniform(-amp, amp) * t / t.max()
        return np.clip(drift + rng.normal(0, b / 6, n), -b, b)
    if kind == 'AR(1), rho 0.8, clipped at b':
        e = np.empty(n)
        e[0] = rng.normal(0, b / 2)
        for i in range(1, n):
            e[i] = RHO * e[i - 1] + rng.normal(0, b / 2 * math.sqrt(1 - RHO ** 2))
        return np.clip(e, -b, b)
    raise ValueError(kind)


KINDS = ['gaussian, truncated at 2 sigma', 'gaussian, untruncated (bound can fail)',
         'uniform on [-b, b]', 'constant bias + small noise', 'gain error + small noise',
         'linear drift ±0.3b', 'linear drift ±0.5b', 'linear drift ±0.7b',
         'AR(1), rho 0.8, clipped at b', CALIBRATED,
         'drift from zero ±0.3b', 'drift from zero ±0.5b', 'drift from zero ±0.7b']


def run(s, trials, seed):
    rng = np.random.default_rng(seed)
    tt = s.truth_target
    out = {}
    for kind in KINDS:
        sig2 = known_sigma(kind, s) ** 2
        cov = dict(known=0, joint=0, estimated=0, F=0, drift_term=0, ar1=0)
        w = dict(known=[], joint=[], F=[], drift_term=[], ar1=[])
        chi_q = float(chi2.ppf(0.95, s.p))
        set_cov = set_empty = 0
        set_w = []
        for _ in range(trials):
            y = s.truth_y + errors(kind, rng, s)
            p1 = s.profile(s.rss_plain(y))
            m1 = p1.min()
            cov['known'] += (p1[tt] - m1) / sig2 <= CHI
            w['known'].append(s.interval(p1, lambda p, m=m1, v=sig2: (p - m) / v <= CHI))
            # projection of the joint 95% likelihood region (sigma known, q = p)
            cov['joint'] += (p1[tt] - m1) / sig2 <= chi_q
            w['joint'].append(s.interval(p1, lambda p, m=m1, v=sig2, c=chi_q: (p - m) / v <= c))
            cov['estimated'] += s.n * math.log(p1[tt] / m1) <= CHI
            thr = 1 + s.F / (s.n - s.p)
            cov['F'] += p1[tt] / m1 <= thr
            w['F'].append(s.interval(p1, lambda p, m=m1, c=thr: p / m <= c))
            p2 = s.profile(s.rss_drift(y))
            m2 = p2.min()
            thr2 = 1 + s.F_drift / (s.n - s.p - 1)
            cov['drift_term'] += p2[tt] / m2 <= thr2
            w['drift_term'].append(s.interval(p2, lambda p, m=m2, c=thr2: p / m <= c))
            p3 = s.profile(s.rss_ar1(y))
            m3 = p3.min()
            cov['ar1'] += p3[tt] / m3 <= thr
            w['ar1'].append(s.interval(p3, lambda p, m=m3, c=thr: p / m <= c))
            ext, has_truth = s.compatible_extent(y)
            if ext is None:
                set_empty += 1
            else:
                set_w.append(ext[1] - ext[0])
                set_cov += has_truth
        out[kind] = {
            **{f'coverage_{k}': v / trials for k, v in cov.items()},
            **{f'median_width_{k}': float(np.median([b - a for a, b in v]))
               for k, v in w.items()},
            'compatible_set_coverage': set_cov / trials,
            'compatible_set_empty': set_empty / trials,
            'compatible_set_silent_miss': 1 - set_cov / trials - set_empty / trials,
            'sigma_known': known_sigma(kind, s),
            'median_compatible_set_width': float(np.median(set_w)) if set_w else None,
        }
        r = out[kind]
        print(f"  widths: known {r['median_width_known']:.3f}", end='  ')
        print(f"{s.name:13s} {kind:40s} known {r['coverage_known']:6.1%} est "
              f"{r['coverage_estimated']:6.1%} F {r['coverage_F']:6.1%} drift-term "
              f"{r['coverage_drift_term']:6.1%} AR1 {r['coverage_ar1']:6.1%} | set "
              f"{r['compatible_set_coverage']:6.1%} (empty {r['compatible_set_empty']:.1%}) | "
              f"widths F {r['median_width_F']:.3f} drift {r['median_width_drift_term']:.3f} "
              f"set {r['median_compatible_set_width']}", flush=True)
    return out


def main(trials=4000):
    settings = [Setting(bod_setting([1, 2, 3, 4, 5, 7], 'bod')),
                Setting(bod_setting(np.linspace(1, 7, 12), 'bod_n12')),
                Setting(theophylline_setting())]
    names = sys.argv[1:]
    path = Path(os.environ.get('COVERAGE_OUT', ROOT / 'studies/results/coverage.json'))
    results = json.loads(path.read_text()) if path.exists() else {}
    for k, s in enumerate(settings):
        if names and s.name not in names:
            continue
        results[s.name] = {
            'n': s.n, 'bound': s.bound, 'target': s.target_name,
            'truth_target': float(s.target_grid[s.truth_target]),
            'truth_amplitude': s.truth_amp, 'trials': trials,
            'note': 'numerical study; nothing here is certified',
            'results': run(s, trials, seed=k + 1)}
        path.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main()
