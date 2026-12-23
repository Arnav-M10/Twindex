"""Exact lower bound for any single-datum axis-aligned cover of the local SIBR box.
All integers. See Proof.md for the residual and continuation argument."""

import json
import sys
from pathlib import Path

Y = (8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4)
D = 10**12
U = 2**144
SUB = 8
ORDER = 34


def covered(point, bound):
    beta, gamma, delta = point
    den = SUB * D * U
    s, i, b = 759 * U // 763, U // 763, 3 * U // 763
    err = 1
    mask = 0
    for step in range(13 * SUB):
        S, infectious, B = [s], [i], [b]
        for k in range(ORDER):
            prod = beta * sum(x * y for x, y in zip(S, reversed(infectious), strict=True))
            div = (k + 1) * den
            S.append(-prod // div)
            infectious.append((prod - gamma * infectious[k] * U) // div)
            B.append(((gamma * infectious[k] - delta * B[k]) * U) // div)
        # Integrate absolute defect in normalized time, in units of 1/U.
        # Low terms each have integral <= 1 unit from integer division.
        ti = 0
        tail = 0
        for k in range(ORDER + 1):
            ti += abs(infectious[ORDER - k])
            tail += abs(S[k]) * ti
        defect = (
            ORDER
            + 1
            + (beta * tail + U * ((gamma + delta) * abs(infectious[-1]) + delta * abs(B[-1])))
            // den
        )
        # Infinity-norm Lipschitz bound inside a radius 1/128 tube.
        mag = sum(map(abs, S)) + sum(map(abs, infectious)) + U // 64
        lip = max(beta * mag + gamma * U, (gamma + delta) * U)
        if not 0 <= lip < den:
            raise ArithmeticError("refine step")
        # exp(lip/den) <= (1-lip/(8*den))**-8
        err = 1 + (err + defect) * (8 * den) ** 8 // (8 * den - lip) ** 8
        if err >= U // 128:
            raise ArithmeticError((step, err))
        s, i, b = sum(S), sum(infectious), sum(B)
        if (step + 1) % SUB == 0:
            j = step // SUB
            if (abs(763 * b - Y[j] * U) + 763 * err) * D <= bound * U:
                mask |= 1 << j
    return mask


def edge(job):
    a, b, bound = job
    mask = 0
    for q in [(a[0], a[1], b[2]), (b[0], b[1], a[2]), (b[0], a[1], b[2])]:
        mask |= covered(q, bound)
    return ((1 << 13) - 1) ^ mask


def check(path, workers):
    from concurrent.futures import ProcessPoolExecutor

    data = json.loads(Path(path).read_text())
    chain = data["points"]
    bound = data["bound"]
    if type(bound) is not int or not bound > 0 or len(chain) < 2:
        raise ValueError
    for p in chain:
        if len(p) != 3 or any(
            type(x) is not int or not lo * D <= 10000 * x <= hi * D
            for x, lo, hi in zip(p, (27356, 8918, 4260), (29356, 10918, 4660), strict=True)
        ):
            raise ValueError("point outside prior")
    jobs = []
    for a, b in zip(chain[:-1], chain[1:], strict=True):
        if not (a[0] < b[0] and a[1] < b[1] and a[2] > b[2]):
            raise ValueError("nonmonotone")
        jobs.append((a, b, bound))
    with ProcessPoolExecutor(workers) as pool:
        bad = [(j, m) for j, m in enumerate(pool.map(edge, jobs, chunksize=4)) if m]
    if bad:
        raise ValueError(("uncovered days", bad[:10], len(bad)))
    print(path, "bound", bound, "/", D, "single-datum lower bound", len(chain), flush=True)


if __name__ == "__main__":
    for path in sys.argv[2:]:
        check(path, int(sys.argv[1]))
