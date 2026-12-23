"""Reference chain test. Point integration by degree 32 polynomials on eighth-days.
Use a sup defect and a rational exponential bound, with no external imports."""

from twindex_ref import keys, require


def observations(pt, tol):
    scale = 10**12
    unit = 1 << 152
    factor = 8 * unit * scale
    sir = len(pt) == 2
    beta, rate = pt[:2]
    leave = 0 if sir else pt[2]
    s, x, z = [p * unit // 763 for p in ((760, 3, 0) if sir else (759, 1, 3))]
    radius = 1
    degree = 32
    for obs in (8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4):
        for _ in range(8):
            a, b, c = [s], [x], [z]
            for n in range(1, degree + 1):
                v = beta * sum(map(int.__mul__, a, reversed(b)))
                r = rate * unit * b[-1]
                den = factor * n
                a.append(-(v // den))
                b.append((v - r) // den)
                c.append((r - leave * unit * c[-1]) // den)
            remainder = 0
            acc = 0
            for j in range(degree + 1):
                acc += abs(a[-1 - j])
                remainder += acc * abs(b[j])
            high = beta * remainder + unit * (rate * abs(b[-1]) + leave * abs(c[-1]))
            defect = degree * (degree + 1) // 2 + high // factor + 1
            lipschitz = max(
                beta * (sum(map(abs, a)) + sum(map(abs, b)) + unit // 128) + rate * unit,
                (rate + leave) * unit,
            )
            require(lipschitz < factor)
            radius = ((radius + defect) * (factor * 16) ** 16) // (
                factor * 16 - lipschitz
            ) ** 16 + 1
            require(radius * 256 < unit)
            s, x, z = sum(a), sum(b), sum(c)
        yield (abs((x if sir else z) * 763 - obs * unit) + 763 * radius) * scale <= tol * unit


def verify(obj):
    keys(obj, {"kind", "area", "bound", "points"})
    domain = {
        "local": [(27356, 29356), (8918, 10918), (4260, 4660)],
        "full": [(10000, 60000), (2000, 30000), (1000, 20000)],
        "sir": [(10000, 40000), (1000, 10000)],
    }[obj["area"]]
    pts = obj["points"]
    bound = obj["bound"]
    require(
        type(pts) is list and 2 <= len(pts) <= 100000 and type(bound) is int and 0 < bound < 10**15
    )
    prev = None
    for q in pts:
        require(type(q) is list and len(q) == len(domain))
        for j, (lo, hi) in enumerate(domain):
            require(type(q[j]) is int and lo * 10**8 <= q[j] <= hi * 10**8)
        if prev is not None:
            left, u = prev, q
            if len(q) == 2:
                require(left[0] < u[0] and left[1] > u[1])
                corners = [(u[0], left[1]), (left[0], u[1]), tuple(u)]
                corners.extend(
                    (left[0] + (u[0] - left[0]) * i // 10, left[1] + (u[1] - left[1]) * k // 10)
                    for i in range(11)
                    for k in range(11)
                )
            else:
                require(left[0] < u[0] and left[1] < u[1] and left[2] > u[2])
                corners = [(u[0], left[1], u[2]), (u[0], u[1], left[2]), (left[0], left[1], u[2])]
            need = set(range(13))
            for corner in corners:
                need.difference_update(i for i, ok in enumerate(observations(corner, bound)) if ok)
                if not need:
                    break
            require(not need)
        prev = q
    return dict(verdict="VALID", single_lower=len(pts))
