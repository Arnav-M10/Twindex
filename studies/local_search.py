"""How often does ordinary local optimisation find the end of a parameter range?

SLSQP (scipy, default settings, differences for gradients) minimises or maximises beta subject to
every bound, from random starts in the parameter box and from the best fit. A run counts as
successful if its result meets the bounds to 1e-6 and lies within 1% of the width of the proved
range from the proved end. Nothing here is a proof; the certificates supply the reference.

Run: PYTHONPATH=.:studies python studies/local_search.py
Writes studies/results/local_search.json.
"""
import json
import warnings
from fractions import Fraction

import numpy as np
from one_datum_floor import RESULTS, setting
from scipy.optimize import minimize

RANGES = (("sir", 40, 1.60077213, 1.77449732), ("sir_i0", 40, 1.40186, 2.04249),
          ("sibr", 30, 2.68251, 3.61650))
STARTS = 100


def run(miss, box, start, sign, bound):
    wide = np.ptp(box, axis=1)

    def slack(z):
        r = miss((box[:, 0] + z * wide)[None])[:, 0]
        return np.r_[bound - r, bound + r] / bound
    got = minimize(lambda z: sign * z[0], (start - box[:, 0]) / wide, method="SLSQP",
                   bounds=[(0, 1)] * len(box), constraints={"type": "ineq", "fun": slack},
                   options={"maxiter": 500})
    good = np.isfinite(got.x).all() and slack(got.x).min() > -1e-6
    return bool(good), bool(got.success), float(box[0, 0] + got.x[0] * wide[0])


def main():
    warnings.simplefilter("ignore")
    np.seterr(all="ignore")
    rows = []
    for name, pupils, low, high in RANGES:
        miss, _, _, at = setting(name)
        import flu_models
        box = np.array([[float(Fraction(v)) for v in ab]
                        for ab in flu_models.problem(name, 1).box])
        rng = np.random.default_rng(1)
        starts = box[:, 0] + rng.random((STARTS, len(box))) * np.ptp(box, axis=1)
        for end, sign, proved in (("min", 1, low), ("max", -1, high)):
            got = [run(miss, box, s, sign, float(pupils)) for s in [at, *starts]]
            near = [good and abs(v - proved) < .01 * (high - low) for good, _, v in got]
            wrong = [ok and good and not n for (good, ok, _), n in zip(got, near, strict=True)]
            rows.append({"model": name, "bound": pupils, "end": end, "proved": proved,
                         "from best fit": got[0][2], "best fit start succeeds": bool(near[0]),
                         "random starts": STARTS, "succeed": sum(near[1:]),
                         "report success at a feasible point elsewhere": sum(wrong[1:]),
                         "median there": float(np.median(
                             [g[2] for g, w in zip(got[1:], wrong[1:], strict=True) if w]
                             or [np.nan])),
                         "end without a feasible point": sum(not g for g, _, _ in got[1:])})
            print(rows[-1], flush=True)
    text = json.dumps(rows, indent=1).replace("NaN", "null")
    (RESULTS / "local_search.json").write_text(text + "\n")


if __name__ == "__main__":
    main()
