"""Independent exact replay of compact SIBR proofs. Input represents midpoint
splits on one of two fixed priors. Only integer weights and zero-based days."""

from fractions import Fraction as Q

from twindex_ref import keys, rational, require

D = 2**56
day_counts = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
# The symmetric monomials are encoded by sorted lists of axis numbers.
mon = [(), (0,), (1,), (2,), (0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
inc = [
    (a, b, mon.index(tuple(sorted(x + y))))
    for a, x in enumerate(mon)
    for b, y in enumerate(mon)
    if len(x + y) <= 2 and 2 not in x + y
]
linear = [[mon.index(tuple(sorted((j,) + x))) for x in mon[:4]] for j in range(3)]


def div(x, m):
    q = abs(x) // m
    return q if x >= 0 else -q


def times(poly, axis, mid, width):
    v = [mid[axis] * x for x in poly]
    for index, j in enumerate(linear[axis]):
        v[j] += width[axis] * poly[index]
    return v


def series(initial, mid, width):
    a, b, c = ([row] for row in initial)
    for n in range(1, 15):
        # Product coefficients in the time and parameter powers.
        term = [0] * 10
        for av, bv in zip(a, reversed(b), strict=True):
            for idx, r, k in inc:
                term[k] += av[idx] * bv[r]
        infection = times([div(z, D) for z in term], 0, mid, width)
        admission = times(b[-1], 1, mid, width)
        discharge = times(c[-1], 2, mid, width)
        scale = n * 8 * D
        a.append([div(-v, scale) for v in infection])
        b.append([div(x - y, scale) for x, y in zip(infection, admission, strict=True)])
        c.append([div(x - y, scale) for x, y in zip(admission, discharge, strict=True)])
    return a, b, c


def truncation(polys, mid, width):
    # Count products by the part actually retained; subtract from the total.
    sa, ia, ba = ([[abs(x) for x in p] for p in row] for row in polys)
    mass_s = sum(map(sum, sa))
    mass_i = sum(map(sum, ia))
    total = mass_s * mass_i
    accepted = second = 0
    for u, v, j in inc:
        accum = 0
        for k in range(15):
            accum += ia[k][v]
            term = sa[13 - k][u] * accum if k < 14 else 0
            accepted += term
            if j >= 4:
                second += term
    flow = ((total - accepted) // D + 1) * (mid[0] + width[0]) + (second // D + 1) * width[0]

    def missed(a, i):
        return sum(a[-1]) * (mid[i] + width[i]) + sum(sum(row[4:]) for row in a[:-1]) * width[i]

    entrance = missed(ia, 1)
    loss = missed(ba, 2)
    safety = 1052 + 140 * (mid[0] + width[0]) // (8 * D)
    return mass_s, mass_i, [safety + z // (8 * D) for z in (flow, flow + entrance, entrance + loss)]


def propagate(entry, polys, mid, width):
    S, mass_i, defects = truncation(polys, mid, width)
    beta, gamma, delta = mid
    r, t, h = width
    # A constant upper comparison matrix, with rowwise endpoint checks.
    f = beta + r

    def up(x):
        return -((-x) // D)

    top = up(f * mass_i - 2 * beta * polys[1][0][0])
    middle = up(f * S) - gamma + t
    exitbar = list(entry)
    for _ in range(90):
        A = up(f * (S + max(entry[0], exitbar[0])))
        B = up(f * (mass_i + max(entry[1], exitbar[1])))
        needs = []
        for i, row in enumerate(((top, A, 0), (B, middle, 0), (0, gamma + t, h - delta))):
            hi = max(sum(x * y for x, y in zip(row, w, strict=True)) for w in (entry, exitbar))
            needs.append(max(0, entry[i] + defects[i] + div(hi, 8 * D) + 1))
        if all(v >= m for v, m in zip(exitbar, needs, strict=True)):
            return exitbar
        require(max(needs) < D)
        exitbar = [(z + 3 * w) // 4 + w // 512 + 2 for z, w in zip(exitbar, needs, strict=True)]
    raise ValueError("comparison failed")


def weighted(box, terms, tol):
    require(1 <= len(terms) <= 13)
    weights = {}
    for pair in terms:
        require(type(pair) is list and len(pair) == 2)
        i, z = pair
        require(type(i) is int and 0 <= i < 13 and i not in weights)
        require(type(z) is int and 0 < abs(z) < 10**18)
        weights[i] = z
    mid = [round(D * (idx + h) / 2) for idx, h in box]
    width = [-int(min(idx * D - m, m - h * D) // 1) for (idx, h), m in zip(box, mid, strict=True)]
    state = [[D * y // 763] + [0] * 9 for y in (759, 1, 3)]
    bar = [1] * 3
    obs = {}
    for day in range(max(weights) + 1):
        for _ in range(8):
            polys = series(state, mid, width)
            bar = propagate(bar, polys, mid, width)
            state = [list(map(sum, zip(*a, strict=True))) for a in polys]
        if day in weights:
            obs[day] = (state[2], bar[2])
    center = sum(w * (763 * obs[i][0][0] - D * day_counts[i]) for i, w in weights.items())
    penalty = sum(abs(w) * (tol * D + 763 * obs[i][1]) for i, w in weights.items())
    penalty += 763 * sum(
        abs(sum(w * obs[i][0][k] for i, w in weights.items())) for k in range(1, 10)
    )
    require(center > penalty)


def verify(obj):
    keys(obj, {"kind", "claim", "tree", "area", "tol"})
    require(obj["claim"] in ["empty", "exterior"])
    tol = rational(obj["tol"])
    require(tol > 0)
    prior = {
        "full": [(Q(1), Q(6)), (Q(1, 5), Q(3)), (Q(1, 10), Q(2))],
        "local": [
            (Q(6839, 2500), Q(7339, 2500)),
            (Q(4459, 5000), Q(5459, 5000)),
            (Q(213, 500), Q(233, 500)),
        ],
    }[obj["area"]]
    center = [2835572944974570, 991813244401459, 446005294280947]
    seen = 0

    def visit(node, box, depth):
        nonlocal seen
        seen += 1
        require(depth <= 120 and seen <= 200000)
        if node is None:
            require(obj["claim"] == "exterior")
            for (idx, h), c in zip(box, center, strict=True):
                require(idx * 10**15 >= c - 2 * 10**11)
                require(h * 10**15 <= c + 2 * 10**11)
            return 0, 1
        require(type(node) is list and len(node) > 0)
        if type(node[0]) is int:
            j, left, right = node
            require(0 <= j < 3)
            lo, hi = box[j]
            mid = (lo + hi) / 2
            x, y = visit(left, box[:j] + [(lo, mid)] + box[j + 1 :], depth + 1)
            u, v = visit(right, box[:j] + [(mid, hi)] + box[j + 1 :], depth + 1)
            return x + u, y + v
        weighted(box, node, tol)
        return 1, 0

    n, m = visit(obj["tree"], prior, 0)
    return dict(verdict="VALID", outside_leaves=n, unresolved_leaves=m, claim=obj["claim"])
