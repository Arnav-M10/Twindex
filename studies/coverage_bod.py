"""How often does a 95% profile-likelihood interval contain the truth when the
measurement errors are bounded but not independent Gaussian?

BOD model y = theta1 * (1 - exp(-theta2 * t)) at the six times of the real BOD
data, truth = the least-squares fit to those data. Each trial draws errors
e_i with |e_i| <= b (b = 3.2 mg/L, the bound of the certified BOD upper bound
in docs/real-data.md) from one of several error models, then computes the 95%
profile-likelihood interval for theta2:

* ``known``: Gaussian with sigma = b / 2 (so b is 2 sigma);
* ``scaled``: sigma unknown, estimated (profile over a common scale);
* ``F``: sigma unknown, with the small-sample F correction
  (RSS(theta2) / RSS_min <= 1 + F(1, n - 2; 0.95) / (n - 2)), which restores
  95% coverage for Gaussian errors with six points.

theta1 enters linearly, so it is profiled out in closed form, and the profile
over theta2 is evaluated on a fine grid; no optimiser can miss a fit.

The set of parameters compatible with the bound, which Twindex encloses with a
certificate (``twindex ode-sivia``), contains the truth in every trial by
definition: the truth's residuals are the errors, and every error is within b.
So would the whole prior; what matters is how large the set is. Each trial
therefore also records the theta2-extent of the compatible set, computed
exactly on the same grid: theta1 enters linearly and g > 0, so a theta2 is
compatible iff the intervals [(y_i - b)/g_i, (y_i + b)/g_i] and the prior
range of theta1 have a common point. This study certifies nothing.

Run: python studies/coverage_bod.py   (seconds; writes studies/results/coverage_bod.json)
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
T = np.array([1, 2, 3, 4, 5, 7], dtype=float)
Y = np.array([8.3, 10.3, 19.0, 16.0, 15.6, 19.8])
BOUND = 3.2
CHI = 3.841458820694124            # chi2.ppf(0.95, 1)
F95 = 7.708647422176786            # f.ppf(0.95, 1, 4)
GRID = np.geomspace(0.01, 10, 4001)
G = 1 - np.exp(-np.outer(GRID, T))  # g(theta2, t) on the grid
GG = np.sum(G * G, axis=1)


def rss_profile(y):
    """Residual sum of squares minimised over theta1, for each theta2 on the grid."""
    theta1 = (G @ y) / GG
    return np.sum((y - theta1[:, None] * G) ** 2, axis=1)


def truth():
    r = rss_profile(Y)
    j = int(np.argmin(r))
    return float((G[j] @ Y) / GG[j]), float(GRID[j])


def errors(kind, rng, b=BOUND):
    n = len(T)
    if kind == 'gaussian, truncated at 2 sigma':
        e = rng.normal(0, b / 2, n)
        while np.any(np.abs(e) > b):
            bad = np.abs(e) > b
            e[bad] = rng.normal(0, b / 2, bad.sum())
        return e
    if kind == 'uniform on [-b, b]':
        return rng.uniform(-b, b, n)
    if kind == 'constant bias + small noise':
        return np.clip(rng.uniform(-b / 2, b / 2) + rng.normal(0, b / 6, n), -b, b)
    if kind == 'linear drift + small noise':
        drift = rng.uniform(-b * 0.7, b * 0.7) * (T - T.mean()) / (T.max() - T.mean())
        return np.clip(drift + rng.normal(0, b / 6, n), -b, b)
    if kind == 'proportional (gain error)':
        return np.clip(rng.uniform(-1, 1) * b / 20 * truth_y + rng.normal(0, b / 6, n), -b, b)
    raise ValueError(kind)


KINDS = ['gaussian, truncated at 2 sigma', 'uniform on [-b, b]', 'constant bias + small noise',
         'linear drift + small noise', 'proportional (gain error)']
th1, th2 = truth()
truth_y = th1 * (1 - np.exp(-th2 * T))
J_TRUE = int(np.argmin(np.abs(GRID - th2)))
THETA1_BOX = (1.0, 60.0)             # the BOD certificate's prior box for theta1


def compatible_extent(y):
    """[min, max] of theta2 over the bounded-error set (on the grid), or None."""
    lo = np.max((y - BOUND) / G, axis=1)
    hi = np.min((y + BOUND) / G, axis=1)
    ok = np.maximum(lo, THETA1_BOX[0]) <= np.minimum(hi, THETA1_BOX[1])
    return (float(GRID[ok].min()), float(GRID[ok].max())) if ok.any() else None


def covered(y):
    r = rss_profile(y)
    rmin = float(r.min())
    known = (r[J_TRUE] - rmin) / (BOUND / 2) ** 2 <= CHI
    scaled = len(T) * math.log(r[J_TRUE] / rmin) <= CHI
    f_ok = r[J_TRUE] / rmin <= 1 + F95 / (len(T) - 2)
    lo_hi = GRID[r / rmin <= 1 + F95 / (len(T) - 2)]
    return known, scaled, f_ok, float(lo_hi.min()), float(lo_hi.max())


def main(trials=5000, seed=1):
    rng = np.random.default_rng(seed)
    out = {'truth': {'theta1': th1, 'theta2': th2}, 'bound': BOUND, 'trials': trials,
           'note': 'numerical study; the bounded-error compatible set contains the truth '
                   'in every trial by definition', 'results': {}}
    for kind in KINDS:
        known = scaled = f_cov = 0
        widths, set_widths, set_ratio, mle = [], [], [], []
        for _ in range(trials):
            e = errors(kind, rng)
            assert np.all(np.abs(e) <= BOUND)
            y = truth_y + e
            k, s, f, lo, hi = covered(y)
            ext = compatible_extent(y)
            assert ext is not None and ext[0] <= th2 <= ext[1]   # by definition
            set_widths.append(ext[1] - ext[0])
            set_ratio.append(ext[1] / ext[0])
            mle.append(float(GRID[int(np.argmin(rss_profile(y)))]))
            known += k
            scaled += s
            f_cov += f
            widths.append(hi - lo)
        out['results'][kind] = {'coverage_known_sigma': known / trials,
                                'coverage_estimated_sigma': scaled / trials,
                                'coverage_estimated_sigma_F': f_cov / trials,
                                'median_ci_width_F': float(np.median(widths)),
                                'median_compatible_set_width': float(np.median(set_widths)),
                                'median_compatible_set_ratio': float(np.median(set_ratio)),
                                'mean_theta2_estimate': float(np.mean(mle)),
                                'theta2_bias': float(np.mean(mle) - th2)}
        r = out['results'][kind]
        print(f'{kind:32s} CI covers truth: known {known / trials:6.1%}, est '
              f'{scaled / trials:6.1%}, est+F {f_cov / trials:6.1%} | widths: CI(F) '
              f"{r['median_ci_width_F']:.3f}, compatible set {r['median_compatible_set_width']:.3f}"
              f" | theta2 bias {r['theta2_bias']:+.3f}")
    (ROOT / 'studies/results/coverage_bod.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
