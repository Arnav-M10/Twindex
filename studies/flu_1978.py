"""Real data: could anyone have known R0 during the 1978 boarding-school flu outbreak?

Data: boys confined to bed, 22 Jan - 4 Feb 1978, at an English boarding school with
763 pupils (Anonymous, "Influenza in a boarding school", BMJ 1978;1:578; values as
distributed in the R package `outbreaks`, dataset influenza_england_1978_school).

Model: SIR with R0 as a parameter (beta = R0 * gamma keeps it polynomial), the
infected fraction I(t) observed daily, t = 0 on 22 Jan, unknown initial fraction i0.

Noise model (a stated assumption, not a fact): a daily count c is trusted to within
3*sqrt(c) + 5 boys, i.e. a Poisson-like 3-sigma counting error plus 5 boys of
reporting slack. Twindex first certifies that SIR is *consistent* with the full data
under this assumption (a VALID witness). Then, for every prefix of N days, it searches
for the lowest and highest R0 that still fit and certifies the pair: a certified lower
bound on how uncertain R0 was on day N. No upper bound is claimed.

Prospective protocol: the twins for N days are searched from generic initial
guesses fitted to the first N counts only (prefix_start), so they could have been
found on day N. Only the full-data compatibility witness uses all 14 days.

Run: PYTHONPATH=. python studies/flu_1978.py  (writes examples/study/flu_1978/)
"""

import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from twindex.checker import Verdict
from twindex.ode import ODEModel, ODEProblem, check_pair_ode, make_certificate_ode
from twindex.solver_ode import fit_witness_ode, simulate

N_BOYS = 763
DATES = ["22 Jan", "23 Jan", "24 Jan", "25 Jan", "26 Jan", "27 Jan", "28 Jan", "29 Jan",
         "30 Jan", "31 Jan", "1 Feb", "2 Feb", "3 Feb", "4 Feb"]
IN_BED = [3, 8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
MODEL = ODEModel(["S", "I"], ["R0", "gamma", "i0"],
                 ["-R0*gamma*S*I", "R0*gamma*S*I - gamma*I"], ["1 - i0", "i0"], {"I": "I"})
BOX = ((F(1), F(20)), (F(1, 20), F(2)), (F(0), F(1, 20)))
OUT = Path(__file__).resolve().parents[1] / "examples" / "study" / "flu_1978"


def count_bound(c):
    """Assumed noise bound, in boys, for a reported count c (exact rational)."""
    return F(3) * F(str(round(float(np.sqrt(c)), 6))) + 5


def problem(days):
    ms = tuple((F(d), "I", F(IN_BED[d], N_BOYS)) for d in range(days))
    noise = tuple(count_bound(IN_BED[d]) / N_BOYS for d in range(days))
    return ODEProblem(MODEL, ms, max(noise), BOX, target=0, noise=noise)


def _pred(theta, days):
    sol = simulate(MODEL, [F(str(round(float(v), 12))) for v in theta], max(days - 1, 1),
                   rtol=1e-10, atol=1e-13)
    return sol(np.arange(days))[1]


def _ratio(theta, days):
    """Worst measurement misfit as a fraction of its noise bound (numerical)."""
    try:
        y = np.array(IN_BED[:days]) / N_BOYS
        b = np.array([float(count_bound(c)) for c in IN_BED[:days]]) / N_BOYS
        return float(np.max(np.abs(_pred(theta, days) - y) / b))
    except Exception:  # integration failure: treat as incompatible
        return 9.0


def _inside(theta):
    lo, hi = np.array(BOX, dtype=float).T
    return bool(np.all(theta >= lo) and np.all(theta <= hi))


def extreme_r0(days, start, sign, slack=0.9):
    """Numerically push R0 down (sign=+1) or up (sign=-1) while every day fits."""
    def cost(th):
        if not _inside(th):
            return 1e6
        excess = max(0.0, _ratio(th, days) - slack)
        return sign * th[0] + 1e4 * excess
    best = np.array(start, dtype=float)
    for _ in range(3):
        res = minimize(cost, best, method="Nelder-Mead",
                       options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 4000})
        if cost(res.x) < cost(best):
            best = res.x
    return best if _ratio(best, days) <= slack and _inside(best) else None


GENERIC_GUESSES = ([2.0, 0.5, 0.005], [4.0, 0.5, 0.001], [8.0, 0.5, 0.0005])


def prefix_start(days):
    """Prospective start: best minimax fit to the first `days` counts only.

    Uses generic initial guesses and nothing from later days, so each prefix's
    twins could have been found on that day.
    """
    best, best_val = None, np.inf
    for guess in GENERIC_GUESSES:
        x = np.array(guess)
        for _ in range(2):
            x = minimize(lambda th: _ratio(th, days) if _inside(th) else 9.0, x,
                         method="Nelder-Mead",
                         options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 6000}).x
        val = _ratio(x, days) if _inside(x) else 9.0
        if val < best_val:
            best, best_val = x, val
    return best


def rational(theta):
    return [F(str(round(float(v), 8))) for v in theta]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    full = problem(14)
    y = np.array(IN_BED) / N_BOYS
    lsq = minimize(lambda th: float(np.sum((_pred(th, 14) - y) ** 2)), [3.6, 0.45, 0.005],
                   method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-14,
                                                  "maxiter": 4000}).x
    start = lsq
    for _ in range(3):   # minimax refinement from the least-squares fit
        start = minimize(lambda th: _ratio(th, 14) if _inside(th) else 9.0, start,
                         method="Nelder-Mead",
                         options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 6000}).x
    print(f"minimax fit {start}, worst day uses {_ratio(start, 14):.3f} of its bound")
    best = rational(start)
    cand, rep = fit_witness_ode(full, best, segments=32, scales="auto")
    print(f"SIR fit to all 14 days: {rep.verdict.value} at R0 = {float(best[0]):.3f}")
    assert rep.verdict is Verdict.VALID, rep.reasons
    (OUT / "sir_consistent.json").write_text(json.dumps(make_certificate_ode(
        full, [(best, cand)], provenance={"study": "studies/flu_1978.py",
                                          "claim": "SIR is consistent with all 14 days"}),
        indent=1), encoding="utf-8")
    rows = []
    for days in range(3, 15):
        prob = problem(days)
        seed = prefix_start(days)          # prospective: no later counts used
        lo = extreme_r0(days, seed, +1)
        hi = extreme_r0(days, seed, -1)
        row = {"days": days, "through": DATES[days - 1]}
        if lo is None or hi is None:
            row["status"] = "search failed"
            rows.append(row)
            print(days, "search failed")
            continue
        tl, th = rational(lo), rational(hi)
        cl, rl = fit_witness_ode(prob, tl, segments=16, scales="auto")
        ch, rh = fit_witness_ode(prob, th, segments=16, scales="auto")
        gap = abs(th[0] - tl[0])
        pair = check_pair_ode(prob, (tl, cl), (th, ch), gap)
        row.update(r0_low=float(tl[0]), r0_high=float(th[0]), gap=float(gap),
                   verdict=pair.verdict.value, witness_verdicts=[rl.verdict.value,
                                                                 rh.verdict.value])
        if pair.verdict is Verdict.VALID:
            cert = make_certificate_ode(prob, [(tl, cl), (th, ch)], gap, provenance={
                "study": "studies/flu_1978.py", "days_of_data": days,
                "noise_model": "3*sqrt(count) + 5 boys (assumption)",
                "data": "BMJ 1978;1:578 via R package outbreaks"})
            path = OUT / f"r0_pair_day{days:02d}.json"
            path.write_text(json.dumps(cert, indent=1), encoding="utf-8")
            row["certificate"] = path.name
        rows.append(row)
        print(f"{days:2d} days (to {DATES[days - 1]}): R0 in [{float(tl[0]):.2f}, "
              f"{float(th[0]):.2f}] -> {pair.verdict.value}")
    summary = {"data": IN_BED, "dates": DATES, "population": N_BOYS,
               "noise_model": "3*sqrt(count) + 5 boys", "box": [[str(a), str(b)] for a, b in BOX],
               "best_fit": [float(v) for v in best], "rows": rows,
               "seconds": round(time.time() - t0, 1)}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(f"done in {summary['seconds']} s")


if __name__ == "__main__":
    main()
