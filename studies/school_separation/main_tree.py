"""School SIBR compact certificates. This fixed model has its own versioned kind.
Only integer and rational operations are used, including all time propagation.
"""

from fractions import Fraction as F
from typing import Any

from twindex.rational import parse_rational

Box = tuple[tuple[F, F], ...]

PUPILS = (8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4)
U = 1 << 56
K = 14
DEN = 8 * U
SHIFT = ((1, 4, 5, 6), (2, 5, 7, 8), (3, 6, 8, 9))
LIVE = (0, 1, 2, 4, 5, 7)
CENTER = tuple(map(F, ("2.83557294497457", "0.991813244401459", "0.446005294280947")))
PRIORS: dict[str, Box] = {
    "full": ((F(1), F(6)), (F(1, 5), F(3)), (F(1, 10), F(2))),
    "local": tuple(
        (F(x) - F(h), F(x) + F(h))
        for x, h in zip(("2.8356", "0.9918", "0.4460"), ("0.1", "0.1", "0.02"), strict=True)
    ),
}


def require(ok: object) -> None:
    if not ok:
        raise ValueError("school certificate failed")


def trunc(x: int, d: int) -> int:
    return x // d if x >= 0 else -((-x) // d)


def ceil(x: F) -> int:
    return -((-x.numerator) // x.denominator)


def step(
    state: list[list[int]], e: list[int], theta: list[int]
) -> tuple[list[list[int]], list[int]]:
    B, G, H, r, t, d = theta
    s, i, b = ([[x] for x in row] for row in state)
    for k in range(K):
        a = [0] * 10
        for idx in range(k + 1):
            j = k - idx
            x, y = s[0][idx], i[0][j]
            a[0] += x * y
            for m in (1, 2, 4, 5, 7):
                a[m] += x * i[m][j] + y * s[m][idx]
            a[4] += s[1][idx] * i[1][j]
            a[5] += s[1][idx] * i[2][j] + s[2][idx] * i[1][j]
            a[7] += s[2][idx] * i[2][j]
        a = [trunc(x, U) for x in a]
        inf = [B * x for x in a]
        rec = [G * x[k] for x in i]
        out = [H * x[k] for x in b]
        for j in range(4):
            inf[SHIFT[0][j]] += r * a[j]
            rec[SHIFT[1][j]] += t * i[j][k]
            out[SHIFT[2][j]] += d * b[j][k]
        den = DEN * (k + 1)
        for j in range(10):
            s[j].append(trunc(-inf[j], den))
            i[j].append(trunc(inf[j] - rec[j], den))
            b[j].append(trunc(rec[j] - out[j], den))
    sa, ia, ba = ([sum(map(abs, x)) for x in a] for a in (s, i, b))
    ms, mi = sum(sa), sum(ia)
    high = edge = 0
    for j in LIVE:
        for idx in LIVE:
            order = (j > 0) + (j > 3) + (idx > 0) + (idx > 3)
            if order > 2:
                high += sa[j] * ia[idx]
            else:
                v = u = 0
                for k in range(K + 1):
                    u += abs(i[idx][K - k])
                    v += abs(s[j][k]) * u
                high += v
                if order == 2:
                    edge += sa[j] * ia[idx] - v
    inferr = (B + r) * (high // U + 1) + r * (edge // U + 1)
    recerr = sum(G * abs(x[K]) + t * (ia[j] if j >= 4 else abs(x[K])) for j, x in enumerate(i))
    outerr = sum(H * abs(x[K]) + d * (ba[j] if j >= 4 else abs(x[K])) for j, x in enumerate(b))
    rounding = 10 * K * (K + 1) // 2 + 1 + 10 * K * (B + r) // DEN
    defect = [rounding + 1 + w // DEN for w in (inferr, inferr + recerr, recerr + outerr)]
    ds = -((B * (2 * i[0][0] - mi) - r * mi) // U)
    di = -((-B * ms - r * ms) // U) - G + t
    exit_bar = e
    for _ in range(90):
        xs = -((-(B + r) * (ms + max(e[0], exit_bar[0]))) // U)
        xi = -((-(B + r) * (mi + max(e[1], exit_bar[1]))) // U)

        def rates(u: list[int], xs: int = xs, xi: int = xi) -> tuple[int, int, int]:
            x, y, z = u
            return ds * x + xs * y, di * y + xi * x, (G + t) * y - (H - d) * z

        bounds = [
            max(0, x + a + 1 + trunc(max(c, h), DEN))
            for x, a, c, h in zip(e, defect, rates(e), rates(exit_bar), strict=True)
        ]
        if all(idx <= h for idx, h in zip(bounds, exit_bar, strict=True)):
            return [[sum(x) for x in row] for row in (s, i, b)], exit_bar
        require(max(bounds) < U)
        exit_bar = [(x + 3 * y) // 4 + 2 + y // 512 for x, y in zip(exit_bar, bounds, strict=True)]
    raise ValueError("insufficient tube")


def check_leaf(box: Box, node: list[Any], tol: F) -> None:
    weights = {}
    for pair in node:
        require(type(pair) is list and len(pair) == 2)
        j, w = pair
        require(
            type(j) is int
            and 0 <= j < 13
            and j not in weights
            and type(w) is int
            and 0 < abs(w) < 10**18
        )
        weights[j] = w
    p = [round((x + y) * (U // 2)) for x, y in box]
    theta = p + [ceil(max(c - x * U, y * U - c)) for c, (x, y) in zip(p, box, strict=True)]
    state = [[k * U // 763] + [0] * 9 for k in (759, 1, 3)]
    error = [1, 1, 1]
    combo = [0] * 10
    cost = F(0)
    for day in range(max(weights) + 1):
        for _ in range(8):
            state, error = step(state, error, theta)
        if day in weights:
            a = weights[day]
            combo = [x + 763 * a * y for x, y in zip(combo, state[2], strict=True)]
            combo[0] -= U * a * PUPILS[day]
            cost += abs(a) * (tol * U + 763 * error[2])
    require(combo[0] > cost + sum(map(abs, combo[1:])))


def check(obj: dict[str, Any]) -> dict[str, Any]:
    require(
        set(obj) == {"kind", "area", "tol", "tree", "claim"} and obj["kind"] == "sibr_taylor_v1"
    )
    require(type(obj["tol"]) is str)
    tol = parse_rational(obj["tol"])
    require(tol > 0 and obj["claim"] in ("empty", "exterior"))
    stack = [(PRIORS[obj["area"]], obj["tree"], 0)]
    leaves = kept = count = 0
    while stack:
        box, node, depth = stack.pop()
        count += 1
        require(depth <= 120 and count <= 200000)
        if node is None:
            require(
                obj["claim"] == "exterior"
                and all(
                    max(c - x, y - c) <= F(1, 5000) for c, (x, y) in zip(CENTER, box, strict=True)
                )
            )
            kept += 1
            continue
        require(type(node) is list and node)
        if type(node[0]) is list:
            require(len(node) <= 13)
            check_leaf(box, node, tol)
            leaves += 1
        else:
            j, idx, r = node
            require(type(j) is int and 0 <= j < 3)
            x, y = box[j]
            mid = (x + y) / 2
            for ch, side in ((idx, (x, mid)), (r, (mid, y))):
                stack.append((box[:j] + (side,) + box[j + 1 :], ch, depth + 1))
    return dict(outside_leaves=leaves, unresolved_leaves=kept, claim=obj["claim"])
