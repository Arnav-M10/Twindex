"""Upper endpoints for the smallest common error, via ordinary point certificates."""

import json
from fractions import Fraction as F
from pathlib import Path

from cluster_local import local
from flu_models import problem
from propose_chain import fit

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, make_certificate_ode
from twindex.poly import Poly
from twindex_ref import check_certificate as ref


def build(stage):
    d, u, h, kmax = 10**14, 2**180, 8, 42
    if stage:
        x = 2.83557291
        q = [round(t * d) for t in (x, *fit(x))]
        pr = local("-0.000003")
        start = [759, 1, 3]
    else:
        q = [168126678661069, 45242486397048]
        pr = problem("sir", "24.84818")
        start = [760, 3]
    beta, gamma, delta = q if stage else q + [0]
    end = [a * u // 763 for a in start]
    err = 1
    pieces = []
    bars = []
    den = d * u * h
    for _ in range(h * 13):
        states = [[a] for a in end]
        s, infected = states[:2]
        for k in range(kmax):
            v = beta * sum(a * b for a, b in zip(s, reversed(infected), strict=True))
            div = den * (k + 1)
            s.append(-v // div)
            infected.append((v - gamma * infected[k] * u) // div)
            if stage:
                states[2].append(((gamma * infected[k] - delta * states[2][k]) * u) // div)
        tail = sum(abs(s[i]) * sum(map(abs, infected[kmax - i :])) for i in range(kmax + 1))
        high = beta * tail + u * (gamma + delta) * sum(abs(row[-1]) for row in states)
        defect = kmax * (kmax + 1) // 2 + 1 + high // den
        lip = max(
            beta * (sum(map(abs, s)) + sum(map(abs, infected)) + u // 64) + gamma * u,
            (gamma + delta) * u,
        )
        if lip >= den:
            raise ArithmeticError
        rise = 1 + (lip * err + defect * den) // (den - lip)
        bars.append(tuple(Poly([F(err, u), F(rise, u)]) for row in states))
        err += rise
        if err >= u // 128:
            raise ArithmeticError
        pieces.append(tuple(Poly([F(a, u) for a in row]) for row in states))
        end = [sum(row) for row in states]
    cand = ODECandidate([F(j, h) for j in range(h * 13 + 1)], pieces, envelope=bars)
    return make_certificate_ode(pr, [([F(t, d) for t in q], cand)])


if __name__ == "__main__":
    for stage in (False, True):
        obj = build(stage)
        a, b = check_certificate(obj), ref(obj, cells=1)
        print(stage, a.verdict.value, b["verdict"], obj["witnesses"][0]["theta"], flush=True)
        if a.verdict.value != "VALID" or b["verdict"] != "VALID":
            print(str(a)[:350], str(b)[:350])
            continue
        Path("../witnesses/" + ("local" if stage else "sir") + ".json").write_text(json.dumps(obj))
