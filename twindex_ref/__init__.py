"""Independent, deliberately limited replay implementation; see README.md."""

import re
from fractions import Fraction as Q
from math import comb


class Malformed(ValueError):
    pass


def require(condition):
    if not condition:
        raise Malformed("schema or exact hypothesis violation")


def keys(obj, required, optional=()):
    require(type(obj) is dict)
    require(set(required) <= obj.keys() <= set(required) | set(optional))


def rational(value):
    """Separate lexical/decimal parser, sharing only stdlib integer/Fraction arithmetic."""
    require(type(value) is str)
    s = value.strip()
    require(len(s) <= 4000)
    if re.fullmatch(r"[+-]?[0-9]+/[0-9]+", s):
        a, b = s.split("/")
        require(int(b) > 0)
        return Q(int(a), int(b))
    require(re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", s))
    parts = re.split("[eE]", s)
    exponent = int(parts[1]) if len(parts) == 2 else 0
    require(abs(exponent) <= 1000)
    mantissa = parts[0]
    places = len(mantissa.split(".")[1]) if "." in mantissa else 0
    digits = int(mantissa.replace(".", ""))
    power = exponent - places
    return Q(digits * 10 ** max(power, 0), 10 ** max(-power, 0))


def vector(value, length=None):
    require(type(value) is list and (length is None or len(value) == length))
    return [rational(x) for x in value]


def integer(value, lo, hi):
    require(type(value) is int and lo <= value <= hi)
    return value


# Sparse exponent maps, rather than the production dense polynomial class.
def poly(value, limit=400):
    coefficients = vector(value)
    require(0 < len(coefficients) <= limit + 1)
    return {i: c for i, c in enumerate(coefficients) if c}


def add(*polys):
    result = {}
    for p in polys:
        for i, c in p.items():
            result[i] = result.get(i, Q(0)) + c
    return {i: c for i, c in result.items() if c}


def scale(p, c):
    return {i: c * a for i, a in p.items() if c * a}


def multiply(p, q):
    result = {}
    for i, a in p.items():
        for j, b in q.items():
            result[i+j] = result.get(i+j, Q(0)) + a*b
    return {i: c for i, c in result.items() if c}


def power(p, n):
    result = {0: Q(1)}
    for _ in range(n):
        result = multiply(result, p)
    return result


def evaluate(p, x):
    return sum((a * x**i for i, a in p.items()), Q(0))


def interval(p, lo, hi):
    """Natural interval Horner. All four products cover either sign at every step."""
    lower = upper = Q(0)
    for i in range(max(p, default=0), -1, -1):
        products = (lower*lo, lower*hi, upper*lo, upper*hi)
        lower, upper = min(products) + p.get(i, 0), max(products) + p.get(i, 0)
    return lower, upper


def sup_bound(p, cells=16):
    require(type(cells) is int and 1 <= cells <= 4096)
    return max((max(abs(v) for v in interval(p, Q(j, cells), Q(j+1, cells)))
                for j in range(cells)), default=Q(0))


def problem(obj, version):
    required = {"sensors", "data", "epsilon", "box"}
    if version == 2:
        required.add("model")
    keys(obj, required, {"target"})
    m = obj.get("model", {"coefficient_degree": 3, "source": ["1"],
                          "nonlinearity": [{"power": 3, "coefficient": "1"}]})
    keys(m, {"coefficient_degree", "source", "nonlinearity"}, {"boundary"})
    d = integer(m["coefficient_degree"], 0, 20)
    source = poly(m["source"])
    require(max(source, default=0) <= 50)
    boundary = vector(m.get("boundary", ["0", "0"]), 2)
    require(type(m["nonlinearity"]) is list)
    terms = {}
    for term in m["nonlinearity"]:
        keys(term, {"power", "coefficient"})
        n = integer(term["power"], 1, 15)
        a = rational(term["coefficient"])
        require(n % 2 == 1 and n not in terms and a >= 0)
        terms[n] = a
    xs, ys = vector(obj["sensors"]), vector(obj["data"])
    require(len(xs) > 0 and len(xs) == len(ys) and all(0 < x < 1 for x in xs))
    require(len(set(xs)) == len(xs))
    eps = rational(obj["epsilon"])
    require(eps > 0)
    require(type(obj["box"]) is list and len(obj["box"]) == d+1)
    box = [vector(row, 2) for row in obj["box"]]
    require(all(0 <= lo <= hi for lo, hi in box))
    target = integer(obj.get("target", 0), 0, d)
    basis = [{j+k: Q(comb(d, j)*comb(d-j, k)*(-1)**k) for k in range(d-j+1)}
             for j in range(d+1)]
    return dict(source=source, boundary=boundary, terms=terms, xs=xs, ys=ys,
                eps=eps, box=box, target=target, basis=basis)


def residual(pr, p, theta):
    q = add(*(scale(b, t) for b, t in zip(pr["basis"], theta, strict=True)))
    f = add(*(scale(power(p, n), a) for n, a in pr["terms"].items() if a))
    negative_second = {i-2: -i*(i-1)*a for i, a in p.items() if i >= 2}
    return add(negative_second, multiply(q, f), scale(pr["source"], -1))


def sensors(pr, p, rho):
    rows = []
    for x, y in zip(pr["xs"], pr["ys"], strict=True):
        dev = abs(evaluate(p, x) - y)
        rows.append({"deviation": dev, "error_bound": rho*x*(1-x)/2})
    inside = all(r["deviation"] + r["error_bound"] <= pr["eps"] for r in rows)
    outside = any(r["deviation"] - r["error_bound"] > pr["eps"] for r in rows)
    return inside, outside, rows


def boundary_ok(pr, p):
    require([evaluate(p, Q(0)), evaluate(p, Q(1))] == pr["boundary"])


def witness(pr, obj, cells):
    keys(obj, {"theta", "p"})
    theta = vector(obj["theta"], len(pr["box"]))
    p = poly(obj["p"])
    require(all(lo <= t <= hi for t, (lo, hi) in zip(theta, pr["box"], strict=True)))
    boundary_ok(pr, p)
    r = residual(pr, p, theta)
    rho = sup_bound(r, cells)
    inside, outside, rows = sensors(pr, p, rho)
    return dict(verdict="INVALID" if outside else "VALID" if inside else "INCONCLUSIVE",
                rho=rho, sensors=rows, residual=r, theta=theta)


def paving(pr, obj, cells):
    """Independent flat leaf ledger with volume accounting.

    Classified constant-family leaves are replayed. Affine/corner leaves have
    their schema/coverage checked but remain undecided (no proof borrowed).
    """
    require(type(obj["candidates"]) is list)
    candidates = [poly(p) for p in obj["candidates"]]
    keys(obj["claim"], {"upper"}, {"lower"})
    upper = rational(obj["claim"]["upper"])
    lower = rational(obj["claim"]["lower"]) if "lower" in obj["claim"] else None
    require(upper >= 0 and (lower is None or lower >= 0))
    stack = [(obj["paving"], pr["box"], 0)]
    ledger, verdicts = [], []
    candidate_bounds = {}
    nodes = 0
    while stack:
        node, box, depth = stack.pop()
        nodes += 1
        require(nodes <= 200000 and depth <= 200)
        require(type(node) is dict)
        if "split" in node:
            keys(node, {"split", "at", "children"})
            axis = integer(node["split"], 0, len(box)-1)
            at = rational(node["at"])
            require(box[axis][0] < at < box[axis][1])
            require(type(node["children"]) is list and len(node["children"]) == 2)
            left, right = [list(iv) for iv in box], [list(iv) for iv in box]
            left[axis][1], right[axis][0] = at, at
            stack.extend(zip(node["children"], (left, right), (depth+1, depth+1), strict=True))
            continue
        status = node.get("status")
        require(status in ("inside", "outside", "unresolved"))
        if status == "unresolved":
            keys(node, {"status"})
        else:
            if "corners" in node:
                keys(node, {"status", "corners"})
                require(type(node["corners"]) is list and len(node["corners"]) == 2)
                refs = node["corners"]
            else:
                keys(node, {"status", "p"}, {"s"})
                refs = [node["p"]]
                if "s" in node:   # an empty list means no sensitivities, as for boxes
                    require(type(node["s"]) is list and len(node["s"]) in (0, len(box)))
                    refs += node["s"]
            for index in refs:
                integer(index, 0, len(candidates)-1)
            if node.get("s") or "corners" in node:
                verdicts.append("INCONCLUSIVE")
            else:
                p = candidates[node["p"]]
                index = node["p"]
                if index not in candidate_bounds:
                    boundary_ok(pr, p)
                    # Bound the parameter-affine residual term by term, with no
                    # production midpoint expansion or candidate-cache objects.
                    f = add(*(scale(power(p, n), a) for n, a in pr["terms"].items() if a))
                    constant = residual(pr, p, [Q(0)] * len(box))
                    candidate_bounds[index] = (
                        sup_bound(constant, cells),
                        [sup_bound(multiply(b, f), cells) for b in pr["basis"]])
                base, components = candidate_bounds[index]
                rho = base + sum((hi * bound for (_, hi), bound in
                                  zip(box, components, strict=True)), Q(0))
                inside, outside, _ = sensors(pr, p, rho)
                proved, disproved = (inside, outside) if status == "inside" else (outside, inside)
                verdicts.append("VALID" if proved else "INVALID" if disproved else "INCONCLUSIVE")
        ledger.append((status, box))
    # Split construction establishes coverage even for degenerate prior axes.
    # Independent flat-box volume accounting adds a second check for nondegenerate priors.
    def volume(box):
        result = Q(1)
        for lo, hi in box:
            result *= hi-lo
        return result
    require(sum((volume(b) for _, b in ledger), Q(0)) == volume(pr["box"]))
    k = pr["target"]
    def hull(statuses):
        intervals = [b[k] for s, b in ledger if s in statuses]
        return (min(i[0] for i in intervals), max(i[1] for i in intervals)) if intervals else None
    inner, outer = hull({"inside"}), hull({"inside", "unresolved"})
    L = inner[1]-inner[0] if inner else None
    U = outer[1]-outer[0] if outer else Q(0)
    if upper < U or (lower is not None and (L is None or lower > L)):
        verdicts.append("INVALID")
    verdict = next((v for v in ("INVALID", "INCONCLUSIVE") if v in verdicts), "VALID")
    return dict(verdict=verdict, certified_lower=L, certified_upper=U, hull=outer,
                leaves={s: sum(t == s for t, _ in ledger)
                        for s in ("inside", "outside", "unresolved")})


def tight_sup(p, cells):
    """min of interval Horner and the centred (Taylor-shift) form; both are sound.

    Interval Horner tightens only linearly in the cell width where monomial
    coefficients cancel (near x = 1 for Bernstein-basis products); the centred
    form tightens quadratically there.
    """
    from twindex_ref.ode import sup_abs
    dense = [p.get(i, Q(0)) for i in range(max(p, default=-1) + 1)]
    return min(sup_bound(p, cells), sup_abs(dense, cells))


def box_claim(pr, obj, cells):
    """1-D box: every theta in centre +- half_width is compatible ('inside') or none is.

    Constant candidates use r(theta) = r(c) + sum_j (theta_j - c_j) b_j f(p), an
    exact identity because r is affine in theta. Corner boxes use THEORY
    Theorem 6 (monotone ordering). Affine-sensitivity families stay undecided.
    """
    b = obj["box"]
    keys(b, {"center", "half_width"}, {"p", "sensitivities", "corners"})
    require(("p" in b) != ("corners" in b))
    require(not ("corners" in b and "sensitivities" in b))
    keys(obj["claim"], {"status"})
    status = obj["claim"]["status"]
    require(status in ("inside", "outside"))
    n = len(pr["box"])
    c, h = vector(b["center"], n), vector(b["half_width"], n)
    require(len(c) == n and len(h) == n and all(v >= 0 for v in h))
    require(all(lo <= cj - hj and cj + hj <= hi
                for (lo, hi), cj, hj in zip(pr["box"], c, h, strict=True)))
    if "corners" in b:
        require(type(b["corners"]) is list and len(b["corners"]) == 2)
        p_lo, p_hi = (poly(q) for q in b["corners"])
        boundary_ok(pr, p_lo)
        boundary_ok(pr, p_hi)
        alpha, beta = pr["boundary"]
        if alpha < 0 or beta < 0:
            return {"verdict": "INVALID"}
        # g >= 0 on [0, 1]: proved by interval lower bounds, disproved by a sample.
        lows = [interval(pr["source"], Q(j, cells), Q(j + 1, cells))[0] for j in range(cells)]
        if any(evaluate(pr["source"], Q(j, cells)) < 0 for j in range(cells + 1)):
            return {"verdict": "INVALID"}
        if min(lows, default=Q(0)) < 0 and pr["source"]:
            return {"verdict": "INCONCLUSIVE"}
        lo = [cj - hj for cj, hj in zip(c, h, strict=True)]
        hi = [cj + hj for cj, hj in zip(c, h, strict=True)]
        rho_lo = tight_sup(residual(pr, p_lo, lo), cells)
        rho_hi = tight_sup(residual(pr, p_hi, hi), cells)
        rows, inside, outside = [], True, False
        for x, y in zip(pr["xs"], pr["ys"], strict=True):
            bar = x * (1 - x) / 2
            low, high = evaluate(p_hi, x) - rho_hi * bar, evaluate(p_lo, x) + rho_lo * bar
            inside = inside and y - pr["eps"] <= low and high <= y + pr["eps"]
            outside = outside or low > y + pr["eps"] or high < y - pr["eps"]
            rows.append({"range": (low, high)})
    else:
        p = poly(b["p"])
        boundary_ok(pr, p)
        if "sensitivities" in b:
            require(type(b["sensitivities"]) is list and len(b["sensitivities"]) in (0, n))
            sens = [poly(q) for q in b["sensitivities"]]
            for q in sens:
                require(evaluate(q, Q(0)) == 0 and evaluate(q, Q(1)) == 0)
            if sens:
                return {"verdict": "INCONCLUSIVE"}
        f = add(*(scale(power(p, k), a) for k, a in pr["terms"].items() if a))
        rho = tight_sup(residual(pr, p, c), cells) + sum(
            (hj * tight_sup(multiply(basis, f), cells)
             for hj, basis in zip(h, pr["basis"], strict=True) if hj), Q(0))
        inside, outside, rows = sensors(pr, p, rho)
    proved, disproved = (inside, outside) if status == "inside" else (outside, inside)
    verdict = "VALID" if proved else "INVALID" if disproved else "INCONCLUSIVE"
    return dict(verdict=verdict, sensors=rows)


def load(data):
    """Decode certificate bytes (gzip or not) as strictly as the main checker:
    UTF-8 JSON with no duplicate keys, no floats and no NaN or Infinity."""
    import gzip
    import json
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)

    def no_duplicates(pairs):
        out = dict(pairs)
        require(len(out) == len(pairs))
        return out

    def no_float(text):
        raise ValueError("floating-point number in certificate: " + text)

    return json.loads(data.decode("utf-8"), object_pairs_hook=no_duplicates,
                      parse_float=no_float, parse_constant=no_float)


def check_certificate(obj, cells=16):
    """Return plain exact quantities. Unsupported backends are explicitly skipped."""
    try:
        require(type(obj) is dict)
        kind = obj.get("kind")
        if kind in ("witness_ode", "pair_ode", "box_ode", "paving_ode"):
            from twindex_ref import ode
            try:
                if kind in ("box_ode", "paving_ode"):
                    return ode.check_bounds(obj, cells)
                return ode.check(obj, cells)
            except ode.Unsupported:
                return {"verdict": "UNSUPPORTED"}
        if kind not in ("witness", "pair", "paving", "box") or "transform" in obj:
            return {"verdict": "UNSUPPORTED"}
        required = {"format", "version", "kind", "problem"}
        required |= ({"paving", "candidates", "claim"} if kind == "paving" else
                     {"box", "claim"} if kind == "box" else {"witnesses"})
        if kind == "pair":
            required.add("claim")
        keys(obj, required, {"provenance"})
        require(obj["format"] == "twindex-certificate")
        version = integer(obj["version"], 1, 2)
        require(type(obj.get("provenance", {})) is dict)
        pr = problem(obj["problem"], version)
        if kind == "paving":
            return paving(pr, obj, cells)
        if kind == "box":
            return box_claim(pr, obj, cells)
        expected = 1 if kind == "witness" else 2
        require(type(obj["witnesses"]) is list and len(obj["witnesses"]) == expected)
        # Parse both witnesses even if one is mathematically inconclusive.
        reports = [witness(pr, w, cells) for w in obj["witnesses"]]
        if kind == "witness":
            return reports[0]
        keys(obj["claim"], {"gap"})
        gap = rational(obj["claim"]["gap"])
        actual = abs(reports[0]["theta"][pr["target"]]-reports[1]["theta"][pr["target"]])
        require(0 <= gap <= actual)
        verdict = next((v for v in ("INVALID", "INCONCLUSIVE")
                        if any(r["verdict"] == v for r in reports)), "VALID")
        return dict(verdict=verdict, witnesses=reports, actual_gap=actual)
    except (Malformed, ValueError, TypeError, KeyError, OverflowError):
        return {"verdict": "INVALID"}
