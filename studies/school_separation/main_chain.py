"""Exact lower bound for any single-datum axis-aligned cover of the local SIBR box.
All integers. See PROOF.md in this directory for the residual and continuation argument."""

from typing import Any


def require(ok: object) -> None:
    if not ok:
        raise ValueError("chain certificate failed")


Y = (8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4)
D = 10**12
U = 2**144
SUB = 8
ORDER = 34


def covered(point: tuple[int, ...], bound: int, sir: bool = False) -> int:
    beta, gamma, delta = point
    den = SUB * D * U
    s, i, b = 759 * U // 763, U // 763, 3 * U // 763
    if sir:
        s, i, b = 760 * U // 763, 3 * U // 763, 0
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
            if (abs(763 * (i if sir else b) - Y[j] * U) + 763 * err) * D <= bound * U:
                mask |= 1 << j
    return mask


def verify(obj: dict[str, Any]) -> dict[str, Any]:
    require(set(obj) == {"kind", "area", "bound", "points"})
    area = obj["area"]
    require(area in ("local", "full", "sir"))
    sir = area == "sir"
    bounds = {
        "local": [(27356, 29356), (8918, 10918), (4260, 4660)],
        "full": [(10000, 60000), (2000, 30000), (1000, 20000)],
        "sir": [(10000, 40000), (1000, 10000)],
    }[area]
    pts = obj["points"]
    tol = obj["bound"]
    require(
        type(tol) is int and 0 < tol < 1000 * D and type(pts) is list and 2 <= len(pts) <= 100000
    )
    for p in pts:
        require(type(p) is list and len(p) == len(bounds))
        for v, (lo, h) in zip(p, bounds, strict=True):
            require(type(v) is int and lo * D <= v * 10000 <= h * D)
    for a, b in zip(pts[:-1], pts[1:], strict=True):
        require(a[0] < b[0] and (a[1] > b[1] if sir else a[1] < b[1] and a[2] > b[2]))
        points = (
            [(a[0], b[1], 0), (b[0], a[1], 0), (*b, 0)]
            if sir
            else [(a[0], a[1], b[2]), (b[0], b[1], a[2]), (b[0], a[1], b[2])]
        )
        mask = 0
        for point in points:
            mask |= covered(point, tol, sir)
        if sir and mask != 8191:
            for j in range(11):
                for k in range(11):
                    if mask != 8191:
                        mask |= covered(
                            (
                                (a[0] * (10 - j) + b[0] * j) // 10,
                                (a[1] * (10 - k) + b[1] * k) // 10,
                                0,
                            ),
                            tol,
                            True,
                        )
        require(mask == 8191)
    return dict(single_lower=len(pts), area=area)
