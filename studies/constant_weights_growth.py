"""Growth of the number of boxes with constant weights, in two examples with exact residuals.

With p, q in [-1/32, 1/32], n = p + q and d = p - q the residuals are
    tilted   1 + 2 (n - d^2) - 8 n^2   and   1 - 2 (n - 4 d^2) - 8 n^2   (example (4)),
    plain    1 + d^2 - 4 n^2 + n       and   1 + d^2 - 4 n^2 - n         (Sect. S14);
their least maximum is 1, at p = q = 0. A box counts as excluded if one residual, or one constant
convex combination, exceeds 1 - s on all of it. The residuals are quadratic, so their minimum over
a box is found at corners, on edges or at the critical point; the best weight by ternary search,
because the minimum is concave in it. Boxes are halved along the longer side, from a square whose
centre is moved off the optimum. Floating point.

    PYTHONPATH=.:studies python studies/constant_weights_growth.py [OUT.json]
"""
import json
import sys

R = 1 / 32
# coefficients of (n, d^2, n^2) in residual - 1
EXAMPLES = {"tilted": ((2, -2, -8), (-2, 8, -8)), "plain": ((1, 1, -4), (-1, 1, -4))}
START = (-0.69 * R, 1.31 * R, -1.23 * R, 0.77 * R)


def least(c, box):
    """Minimum over the box p in [a, b], q in [u, v] of c0 n + c1 d^2 + c2 n^2."""
    a, b, u, v = box
    c0, c1, c2 = c

    def f(p, q):
        n, d = p + q, p - q
        return c0 * n + c1 * d * d + c2 * n * n
    best = min(f(p, q) for p in (a, b) for q in (u, v))
    curve = c1 + c2                                 # second derivative along an edge, halved
    if curve > 0:
        for q in (u, v):                            # c0 + 2 c1 (p-q) + 2 c2 (p+q) = 0
            p = (-c0 + 2 * (c1 - c2) * q) / (2 * curve)
            if a < p < b:
                best = min(best, f(p, q))
        for p in (a, b):
            q = (-c0 + 2 * (c1 - c2) * p) / (2 * curve)
            if u < q < v:
                best = min(best, f(p, q))
    if c1 > 0 and c2 > 0:                           # interior: d = 0, n = -c0 / (2 c2)
        p = -c0 / (4 * c2)
        if a < p < b and u < p < v:
            best = min(best, f(p, p))
    return best


def margin(pair, box, weights):
    """Largest minimum over the allowed combinations."""
    f, g = pair
    one = max(least(f, box), least(g, box))
    if not weights:
        return one

    def value(w):
        return least([w * x + (1 - w) * y for x, y in zip(f, g, strict=True)], box)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        x, y = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if value(x) < value(y):
            lo = x
        else:
            hi = y
    return max(one, value((lo + hi) / 2))


def count(pair, s, weights):
    todo, done = [START], 0
    while todo:
        box = todo.pop()
        if margin(pair, box, weights) > -s:
            done += 1
            continue
        a, b, u, v = box
        if b - a >= v - u:
            todo += [(a, (a + b) / 2, u, v), ((a + b) / 2, b, u, v)]
        else:
            todo += [(a, b, u, (u + v) / 2), (a, b, (u + v) / 2, v)]
    return done


def main():
    out = {}
    for name, pair in EXAMPLES.items():
        out[name] = {"constant": {f"1e-{k}": count(pair, 10.0 ** -k, True) for k in range(2, 13)},
                     "one": {f"1e-{k}": count(pair, 10.0 ** -k, False) for k in range(2, 8)}}
        print(name, out[name], flush=True)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as file:
            file.write(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
