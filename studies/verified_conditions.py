"""Proof that the best fit of an influenza model meets the conditions of the bounded-count theorem.

    PYTHONPATH=.:studies python studies/verified_conditions.py MODEL [RADIUS]

MODEL is sir or sir_i0, P its number of parameters. Every step is an ordinary certificate:
  1. a witness: some parameter meets the bounds times ``upper``;
  2. pavings: outside a small box B none does, so every best fit lies in B;
  3. a paving: in B none meets the bounds times ``lower``;
  4. in B the residuals of all data but P + 1, called J, stay below ``lower``, so that only data
     of J are active at a best fit;
  5. enclosures over B of the derivatives of the data of J with respect to the parameters, which
     are states of the model extended by its variational equations. An interval holds on all of B
     if it holds at the centre (a witness) and the value is never in a long interval on either
     side of it (two pavings), because the value is continuous and B connected.
At a best fit inside the prior some convex combination of the active gradients vanishes (Fritz
John). By 5 any P of the P + 1 gradients are linearly independent everywhere in B. So all
multipliers are positive, J is the active set and W = {0}: every best fit is regular.
The certificates go to studies/results/verified_conditions/MODEL.
"""
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import flu_models as fm
import numpy as np

import twindex
import twindex.search_limit as search
from twindex.certificate_files import read_certificate_file, write_certificate_file
from twindex.ode import ODEModel, ODEProblem

OUT = Path(__file__).parent / "results" / "verified_conditions"
LONG = F(50)                       # length of the intervals that a derivative is proved to avoid


def extended(name):
    """The model with the derivatives of its states with respect to the parameters as states."""
    par = ["beta", "gamma", "i0"][:len(fm.MODELS[name][1])]
    states, rhs = ["S", "I"], ["-beta*S*I", "beta*S*I - gamma*I"]
    initial = ["760/763", "3/763"] if name == "sir" else ["1 - i0/763", "i0/763"]
    observables = {"I": "I"}
    for p in par:
        s, i = f"S_{p}", f"I_{p}"
        flow = f"beta*({s}*I + S*{i})" + (" + S*I" if p == "beta" else "")
        states += [s, i]
        rhs += [f"-({flow})", f"{flow} - gamma*{i}" + (" - I" if p == "gamma" else "")]
        initial += ["-1/763", "1/763"] if p == "i0" else ["0", "0"]
        observables[i] = i
    return ODEModel(states, par, rhs, initial, observables)


def determinant(rows):
    """Interval determinant by expansion along the first row."""
    if len(rows) == 1:
        return rows[0][0]
    low = high = F(0)
    for k, (a, b) in enumerate(rows[0]):
        c, d = determinant([r[:k] + r[k + 1:] for r in rows[1:]])
        ends = [(-1) ** k * x * y for x in (a, b) for y in (c, d)]
        low, high = low + min(ends), high + max(ends)
    return low, high


def main():
    np.seterr(all="ignore")
    name, radius = sys.argv[1], F(sys.argv[2] if len(sys.argv) > 2 else "1/1000")
    out = OUT / name
    out.mkdir(parents=True, exist_ok=True)
    kept = []

    def keep(label, make):
        """Check and store the certificate that make() returns; one that exists is checked again."""
        path = out / f"{label}.json.gz"
        certificate = read_certificate_file(path) if path.exists() else make()
        assert certificate is not None, label
        report = twindex.check(certificate)
        assert report.verdict.name == "VALID", (label, report)
        if not path.exists():
            write_certificate_file(certificate, path)
        kept.append(label)
        print(label, len(certificate.get("candidates", [])) or "", flush=True)

    p = fm.problem(name, 1)
    level, at = search.numerical_best_fit(p, samples=60, starts=4)
    centre = tuple(F(round(v * 10 ** 9), 10 ** 9) for v in at)
    box = tuple((c - radius * (b - a), c + radius * (b - a))
                for c, (a, b) in zip(centre, p.box, strict=True))
    lower, upper = (F(round(level * (1 + s) * 10 ** 6), 10 ** 6) for s in (-2e-3, 1e-5))
    near = tuple(map(float, centre))

    def at_level(bound, where):
        return search._at_level(ODEProblem(p.model, p.measurements, p.epsilon, where, 0), bound)

    keep("1_witness", lambda: search._witness(at_level(upper, p.box), centre))
    rest = list(p.box)
    for k, (lo, hi) in enumerate(box):
        for side, ends in (("below", (rest[k][0], lo)), ("above", (hi, rest[k][1]))):
            where = [*rest[:k], ends, *rest[k + 1:]]
            problem = at_level(upper, where)
            keep(f"2_outside_{p.model.params[k]}_{side}", lambda problem=problem: search.refute(
                problem, workers=2, max_seconds=40000,
                progress=lambda text: print(text, file=sys.stderr, flush=True)).certificate)
        rest[k] = (lo, hi)
    keep("3_inside", lambda: search.refute(at_level(lower, box), near=near).certificate)

    value = search._misfit(search.FloatModel(p), near)[:, 0] * float(p.epsilon)
    size = np.abs(value)
    order = np.argsort(-size)
    active = sorted(int(i) for i in order[:len(p.box) + 1])

    def avoids(model, label, t, state, low, high):
        """Certificates that the state at t is not in the interval for any parameter in B."""
        q = ODEProblem(model, [(t, state, (low + high) / 2)], (high - low) / 2, box, 0)
        keep(label, lambda: search.refute(q).certificate)

    limit = lower * p.epsilon
    for i, (t, state, y) in enumerate(p.measurements):
        if i not in active:                # at the centre below the limit, and never beyond it
            for sign, label in ((-1, "low"), (1, "high")):
                ends = sorted((y + sign * limit, y + sign * (limit + LONG)))
                avoids(p.model, f"4_day{t}_{label}", t, state, *ends)
    quiet = [i for i in range(len(size)) if i not in active]
    q = ODEProblem(p.model, [p.measurements[i] for i in quiet], limit, p.box, 0)
    keep("4_centre", lambda: search._witness(q, centre))

    model = extended(name)
    centre_values, slopes = [], []
    flow = search.FloatModel(ODEProblem(model, [(p.measurements[i][0], f"I_{s}", F(0))
                                                for i in active for s in model.params], 1, box))
    numbers = search._misfit(flow, near, order=1)
    for row, (i, s) in enumerate(itertools.product(active, model.params)):
        t, c = p.measurements[i][0], float(numbers[row, 0])
        # the first-order change over B, and a little more
        change = sum(abs(float(d)) * float(b - a) / 2
                     for d, (a, b) in zip(numbers[row, 1:], box, strict=True))
        pad = 1.05 * change + 1e-4 + 2e-4 * abs(c)
        low, high = (F(round((c + e * pad) * 10 ** 6), 10 ** 6) for e in (-1, 1))
        avoids(model, f"5_day{t}_{s}_low", t, f"I_{s}", low - LONG, low)
        avoids(model, f"5_day{t}_{s}_high", t, f"I_{s}", high, high + LONG)
        centre_values.append(((t, f"I_{s}", (low + high) / 2), (high - low) / 2))
        slopes.append((low, high))
    q = ODEProblem(model, [m for m, _ in centre_values], 1, box, 0,
                   noise=tuple(b for _, b in centre_values))
    keep("5_centre", lambda: search._witness(q, centre))
    n = len(model.params)
    rows = [slopes[k * n:(k + 1) * n] for k in range(n + 1)]
    minors = [determinant([r for k, r in enumerate(rows) if k != left]) for left in range(n + 1)]
    signs = [(-1) ** k * np.sign(float(value[i])) * (1 if m[0] > 0 else -1)
             for k, (i, m) in enumerate(zip(active, minors, strict=True))]
    proved = all(m[0] > 0 or m[1] < 0 for m in minors)
    row = {"model": name, "box": [[str(a), str(b)] for a, b in box], "lower": str(lower),
           "upper": str(upper), "active_days": [str(p.measurements[i][0]) for i in active],
           "slopes": [[[float(a), float(b)] for a, b in r] for r in rows],
           "minors": [[float(a), float(b)] for a, b in minors],
           "same_sign": len(set(signs)) == 1, "proved": proved, "certificates": kept}
    (out / "summary.json").write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("active_days", "minors", "same_sign", "proved")}))


if __name__ == "__main__":
    main()
