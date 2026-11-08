"""The discovery loop on real data: which measurement would have settled it?

Take the certified R0 twins found from the first N days of the 1978 boarding-school
outbreak (studies/flu_1978.py). Re-certify both twins against those N days with
candidates that extend to the end of the outbreak, so their error bounds are proved
at every later day as well. Then, for each later day k:

* exact separation test: if the two certified trajectories differ at day k by more
  than 2 b_k + e1 + e2 (b_k the assumed noise bound of a count at day k, e1 and e2
  the proved candidate errors), then ANY count on day k within its noise bound is
  provably incompatible with at least one of the two twins;
* hindsight with the real count: append the actual day-k count and re-check each
  twin; INVALID proves that twin was ruled out by what was actually observed.

Neither statement says anything about other parameters, the global R0 range or an
optimal schedule. The future-noise rule uses the larger twin prediction, never the
real count, so the separation test does not peek at the answer.

Run: PYTHONPATH=. python studies/flu_1978_next.py [N]   (default N = 5)
"""

import json
import sys
from fractions import Fraction as F
from math import isqrt

from twindex.checker import Verdict
from twindex.measurement import observable_error, observable_value
from twindex.ode import ODEProblem, check_pair_ode, check_witness_ode, make_certificate_ode
from twindex.solver_ode import candidate_ode

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from flu_1978 import BOX, DATES, IN_BED, MODEL, N_BOYS, OUT, count_bound, problem  # noqa: E402

LAST_DAY = 13


def sqrt_up(q):
    """Rational upper bound on sqrt(q) for q >= 0 (to 1e-6)."""
    scale = 10**6
    r = isqrt(int(q * scale * scale)) + 1
    return F(r, scale)


def future_bound(pred_fraction):
    """Assumed noise bound (as a fraction of the school) for a count near the prediction."""
    c = max(pred_fraction, F(0)) * N_BOYS
    return (3 * sqrt_up(c) + 5) / N_BOYS


def extended_witness(prob, theta):
    for segments in (52, 104, 208):
        for delta in (F(1, 10**4), F(1, 10**3), F(1, 10**2)):
            cand = candidate_ode(MODEL, theta, LAST_DAY, segments=segments, degree=12,
                                 delta=delta)
            rep = check_witness_ode(prob, theta, cand)
            if rep.verdict in (Verdict.VALID, Verdict.INVALID):
                return cand, rep
    return cand, rep


def main(days=5):
    src = json.loads((OUT / f"r0_pair_day{days:02d}.json").read_text(encoding="utf-8"))
    thetas = [[F(v) for v in w["theta"]] for w in src["witnesses"]]
    prob = problem(days)
    witnesses = []
    for th in thetas:
        cand, rep = extended_witness(prob, th)
        print(f"R0 = {float(th[0]):.2f}: certified on days 0..{days - 1}, curve to day "
              f"{LAST_DAY}: {rep.verdict.value}")
        assert rep.verdict is Verdict.VALID, rep.reasons
        witnesses.append((th, cand, rep.to_dict()))
    gap = abs(thetas[1][0] - thetas[0][0])
    pair = check_pair_ode(prob, *[(th, c) for th, c, _ in witnesses], gap)
    assert pair.verdict is Verdict.VALID
    rows = []
    for k in range(days, LAST_DAY + 1):
        vals = [observable_value(MODEL, c, "I", F(k)) for _, c, _ in witnesses]
        errs = [observable_error(MODEL, c, "I", F(k), r) for _, c, r in witnesses]
        b = future_bound(max(vals))
        diff = abs(vals[0] - vals[1])
        separates = diff > 2 * b + sum(errs)
        verdicts = []
        for th, _c, _r in witnesses:   # hindsight: add the real count of day k
            ms = prob.measurements + ((F(k), "I", F(IN_BED[k], N_BOYS)),)
            noise = prob.noise + (count_bound(IN_BED[k]) / N_BOYS,)
            later = ODEProblem(MODEL, ms, max(noise), BOX, 0, noise)
            cand2, rep2 = extended_witness(later, th)
            verdicts.append(rep2.verdict.value)
        rows.append({"day": k, "date": DATES[k],
                     "twin_counts": [float(v * N_BOYS) for v in vals],
                     "proved_errors_boys": [float(e * N_BOYS) for e in errs],
                     "assumed_noise_boys": float(b * N_BOYS), "separates": separates,
                     "real_count": IN_BED[k], "twins_after_real_count": verdicts})
        print(f"day {k} ({DATES[k]}): twins predict {float(vals[0] * N_BOYS):6.1f} vs "
              f"{float(vals[1] * N_BOYS):6.1f} boys; separates={separates}; real count "
              f"{IN_BED[k]} -> low twin {verdicts[0]}, high twin {verdicts[1]}")
    cert = make_certificate_ode(prob, [(th, c) for th, c, _ in witnesses], gap, provenance={
        "study": "studies/flu_1978_next.py", "days_of_data": days,
        "note": "candidates extend to day 13, so later-day error bounds are certified"})
    (OUT / f"r0_pair_day{days:02d}_extended.json").write_text(json.dumps(cert, indent=1),
                                                             encoding="utf-8")
    (OUT / f"next_measurement_day{days:02d}.json").write_text(json.dumps(
        {"days_of_data": days, "r0_twins": [float(t[0]) for t in thetas], "rows": rows},
        indent=1), encoding="utf-8")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
