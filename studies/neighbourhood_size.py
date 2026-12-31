"""How large is the neighbourhood of Theorem 8 around a best fit, and which slope L does it need?

The proof uses the weights lambda_l (1 + L a_l.(theta - theta*)), with the multipliers lambda_l and
the gradients a_l at the best fit. For each L this finds the largest cube (in coordinates in which
the parameter box is [-1, 1]^P) on whose samples all weights are positive and the weighted sum of
residuals is not negative at the level of the best fit, so that one box serves every delta. For
comparison: constant weights (L = 0). Floating point on samples, no proof.

Run: PYTHONPATH=.:studies python studies/neighbourhood_size.py sir sir_i0 sibr
The rows are in studies/results/neighbourhood_size.json.
"""
import itertools
import json
import sys

import flu_models
import numpy as np
from one_datum_floor import RESULTS, setting

SHELLS = np.r_[.03, .06, np.linspace(.1, 1, 10)]


def main():
    known = {r["model"]: r for r in json.loads((RESULTS / "optimality_conditions.json").read_text())
             if r["kind"] == "best fit"}
    for name in sys.argv[1:]:
        miss = setting(name, 0)[0]
        got = known[name]
        at = np.array(got["theta"])
        half = np.array([float(hi - lo) / 2 for lo, hi in flu_models.MODELS[name][1]])
        npar = len(at)
        days = [round(d) - 1 for d in got["days"]]
        value = miss(at[None])[:, 0]
        sign = np.sign(value[days])
        best = np.abs(value[days]).mean()
        assert np.ptp(np.abs(value[days])) < 1e-5 * best
        lam = np.array(got["multipliers"])
        lam = lam / lam.sum()
        step = 1e-4
        slopes = np.array([sign * (miss((at + step * half * e)[None])[days, 0]
                                   - miss((at - step * half * e)[None])[days, 0]) / (2 * step)
                           for e in np.eye(npar)])               # parameters by data, scaled
        assert np.abs(slopes @ lam).max() < 1e-3 * np.abs(slopes).max()
        side = 21 if npar == 2 else 7
        cube = np.array(list(itertools.product(np.linspace(-1, 1, side), repeat=npar)))
        cube = cube[np.abs(cube).max(1) == 1]
        points = np.vstack([t * cube for t in SHELLS])

        out = dict.fromkeys(map(float, (0, *np.geomspace(1e-4, 10, 41))), 0.)
        for size in np.geomspace(1e-3, 1, 31):
            x = size * points
            over = lam[:, None] * (sign[:, None] * miss(at + half * x)[days] / best - 1)
            slant = (x @ slopes).T
            for tilt in out:
                weights = 1 + tilt * slant
                if weights.min() > 0 and (weights * over).sum(0).min() > 0:
                    out[tilt] = float(size)
        tilt = max(out, key=out.get)
        row = {"model": name, "best": float(best), "constant weights": out[0.],
                     "L": float(f"{tilt:.2g}"), "half-width": float(f"{out[tilt]:.2g}"),
                     "all": {f"{k:.2g}": float(f"{v:.2g}") for k, v in out.items() if v}}
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
