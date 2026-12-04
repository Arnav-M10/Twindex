"""Independent replay of polynomial ODE ``witness_ode`` / ``pair_ode`` certificates.

Implements THEORY section 7.3 (Theorem 11, tube validation) from the statement,
without production code. See README.md, "Polynomial ODE reference", for the
implementation choices that differ from ``twindex.ode``.

Scope: polynomial right-hand sides only. Elementary models (``exp``, ``sin``,
``cos``, division by non-constants), which production lifts to auxiliary states,
are reported as UNSUPPORTED, as is any expression this parser does not accept.
"""

import re
from fractions import Fraction as Q

from twindex_ref import Malformed, keys, rational, require

LIMITS = {"states": 50, "params": 200, "segments": 2000, "degree": 120,
          "measurements": 100000}
MAX_POWER = 64            # largest polynomial exponent (and total degree) accepted
MAX_TOKENS = 1000         # conservative: production caps syntax nodes at 5000
MAX_BITS = 16384          # derived-target value size cap, as in the contract
ROUND = 1 << 128          # upward rounding grid for propagated bounds (sound)


class Unsupported(Exception):
    """Outside this reference's subset; never counted as a verdict."""


# -- expressions: own tokenizer and recursive-descent parser (no ``ast``) ------------
_TOKEN = re.compile(r"\s*(?:(?P<num>(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
                    r"|(?P<name>[A-Za-z_][A-Za-z0-9_]*)|(?P<op>\*\*|[-+*/()]))")


def tokens(text):
    if type(text) is not str or len(text) > 20000:
        raise Unsupported("expression")
    out, pos, text = [], 0, text.rstrip()
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m or m.end() == pos:
            raise Unsupported("token")
        pos = m.end()
        kind = m.lastgroup
        value = m.group(kind)
        if kind == "num" and value.isdigit() and value[0] == "0" and int(value):
            raise Unsupported("leading zero")     # Python rejects 007
        out.append((kind, value))
    if not out or len(out) > MAX_TOKENS:
        raise Unsupported("size")
    return out


def parse(text):
    """Return a tree: ('num', Q) | ('var', name) | ('neg', x) | (op, a, b) | ('pow', a, k)."""
    toks = tokens(text)
    at = [0]

    def peek():
        return toks[at[0]] if at[0] < len(toks) else (None, None)

    def take(kind=None, value=None):
        k, v = peek()
        if k is None or (kind and k != kind) or (value and v != value):
            raise Unsupported("syntax")
        at[0] += 1
        return v

    def atom():
        k, v = peek()
        if k == "num":
            take()
            return ("num", rational(v))
        if k == "name":
            take()
            if peek() == ("op", "("):
                raise Unsupported("function call")
            return ("var", v)
        take("op", "(")
        inner = expr()
        take("op", ")")
        return inner

    def power():
        base = atom()
        if peek() == ("op", "**"):
            take()
            sign = 1
            if peek() == ("op", "-"):
                take()
                sign = -1
            v = take("num")
            if not v.isdigit() or (v[0] == "0" and int(v)):
                raise Unsupported("exponent")
            return ("pow", base, sign * int(v))
        return base

    def factor():
        if peek() == ("op", "-"):
            take()
            return ("neg", factor())
        if peek() == ("op", "+"):
            take()
            return factor()
        return power()

    def chain(sub, ops):
        node = sub()
        while peek()[0] == "op" and peek()[1] in ops:
            node = (take(), node, sub())
        return node

    def term():
        return chain(factor, ("*", "/"))

    def expr():
        return chain(term, ("+", "-"))

    tree = expr()
    if at[0] != len(toks):
        raise Unsupported("trailing tokens")
    return tree


# Multivariate polynomials: {exponent tuple: Q} over an ordered variable list.
def m_add(a, b, sign=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Q(0)) + sign * c
    return {e: c for e, c in out.items() if c}


def m_mul(a, b):
    out = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            e = tuple(x + y for x, y in zip(e1, e2, strict=True))
            out[e] = out.get(e, Q(0)) + c1 * c2
    out = {e: c for e, c in out.items() if c}
    if any(sum(e) > MAX_POWER for e in out):
        raise Unsupported("degree")
    return out


def to_poly(tree, names):
    n = len(names)
    zero = (0,) * n

    def go(node):
        tag = node[0]
        if tag == "num":
            return {zero: node[1]} if node[1] else {}
        if tag == "var":
            if node[1] not in names:
                raise Unsupported("unknown name")
            e = [0] * n
            e[names.index(node[1])] = 1
            return {tuple(e): Q(1)}
        if tag == "neg":
            return {e: -c for e, c in go(node[1]).items()}
        if tag == "pow":
            if not 0 <= node[2] <= MAX_POWER:
                raise Unsupported("exponent range")
            base, out = go(node[1]), {zero: Q(1)}
            for _ in range(node[2]):
                out = m_mul(out, base)
            return out
        a, b = go(node[1]), go(node[2])
        if tag == "+":
            return m_add(a, b)
        if tag == "-":
            return m_add(a, b, -1)
        if tag == "*":
            return m_mul(a, b)
        # '/': only by a nonzero constant
        if any(any(e) for e in b) or not b:
            raise Unsupported("division by a non-constant")
        d = b[zero]
        return {e: c / d for e, c in a.items()}

    return go(tree)


def value(tree, env):
    """Exact rational value; division by zero is a false claim's input error."""
    def bits(q):
        if max(abs(q.numerator).bit_length(), q.denominator.bit_length()) > MAX_BITS:
            raise Unsupported("value size")
        return q

    def go(node):
        tag = node[0]
        if tag == "num":
            return bits(node[1])
        if tag == "var":
            if node[1] not in env:
                raise Malformed("unknown name")
            return bits(env[node[1]])
        if tag == "neg":
            return -go(node[1])
        if tag == "pow":
            base, k = go(node[1]), node[2]
            require(abs(k) <= 64 and not (base == 0 and k < 0))
            size = max(abs(base.numerator).bit_length(), base.denominator.bit_length())
            if size * abs(k) > MAX_BITS:
                raise Unsupported("value size")
            return bits(base ** k)
        a, b = go(node[1]), go(node[2])
        if tag == "/":
            require(b != 0)
        return bits({"+": a + b, "-": a - b, "*": a * b, "/": a / b if b else a}[tag])

    return go(tree)


def substitute(poly, names, keep, env):
    """Fix the variables in env; return a polynomial over ``keep``."""
    idx = [names.index(k) for k in keep]
    out = {}
    for e, c in poly.items():
        for name, power in zip(names, e, strict=True):
            if power and name in env:
                c *= env[name] ** power
        key = tuple(e[i] for i in idx)
        out[key] = out.get(key, Q(0)) + c
    return {e: c for e, c in out.items() if c}


def differentiate(poly, j):
    out = {}
    for e, c in poly.items():
        if e[j]:
            d = list(e)
            d[j] -= 1
            out[tuple(d)] = out.get(tuple(d), Q(0)) + c * e[j]
    return {e: c for e, c in out.items() if c}


# -- univariate polynomials in tau as dense coefficient lists -------------------------
def u_add(a, b, sign=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + sign * (b[i] if i < len(b) else 0) for i in range(n)]


def u_mul(a, b):
    if not a or not b:
        return []
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def u_eval(p, x):
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def taylor_at(p, m):
    """Coefficients of p(m + x) by repeated synthetic division (Taylor shift)."""
    c = list(p)
    out = []
    while c:
        acc, quotient = Q(0), []
        for coef in reversed(c):
            acc = acc * m + coef
            quotient.append(acc)
        out.append(quotient[-1])
        c = list(reversed(quotient[:-1]))
    return out


def enclose(p, a, b):
    """Rigorous [lo, hi] for p on [a, b] by the centred form p(m) +/- sum |c_k| r^k."""
    m, r = (a + b) / 2, (b - a) / 2
    t = taylor_at(p, m) if p else [Q(0)]
    spread, rk = Q(0), Q(1)
    for c in t[1:]:
        rk *= r
        spread += abs(c) * rk
    return t[0] - spread, t[0] + spread


def sup_abs(p, cells):
    if not any(p):
        return Q(0)
    return max(max(abs(v) for v in enclose(p, Q(j, cells), Q(j + 1, cells)))
               for j in range(cells))


def compose(poly, tpoly, ps):
    """poly(t(tau), p_1(tau), ...) as a univariate polynomial in tau."""
    bases = [tpoly, *ps]
    cache = [{0: [Q(1)]} for _ in bases]

    def pw(i, k):
        while k not in cache[i]:
            top = max(cache[i])
            cache[i][top + 1] = u_mul(cache[i][top], bases[i])
        return cache[i][k]

    out = []
    for e, c in poly.items():
        term = [c]
        for i, k in enumerate(e):
            if k:
                term = u_mul(term, pw(i, k))
        out = u_add(out, term)
    return out


# -- interval arithmetic for the Jacobian over the tube -------------------------------
def i_mul(x, y):
    products = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(products), max(products)


def i_pow(x, k):
    lo, hi = x
    if k == 0:
        return Q(1), Q(1)
    if k % 2 or lo >= 0:
        return lo ** k, hi ** k
    if hi <= 0:
        return hi ** k, lo ** k
    return Q(0), max(-lo, hi) ** k


def i_poly(poly, box):
    lo = hi = Q(0)
    for e, c in poly.items():
        term = (c, c)
        for x, k in zip(box, e, strict=True):
            if k:
                term = i_mul(term, i_pow(x, k))
        lo, hi = lo + term[0], hi + term[1]
    return lo, hi


def up(q):
    """Round up to a multiple of 2**-128."""
    return Q(-((-q.numerator * ROUND) // q.denominator), ROUND)


# -- certificate ---------------------------------------------------------------------
def ident(name):
    require(type(name) is str and name.isidentifier() and name != "t"
            and not name.startswith("__") and name not in ("exp", "sin", "cos"))
    return name


def array(v, limit, nonempty=True):
    require(type(v) is list and len(v) <= limit and (v or not nonempty))
    return v


def strings(v, limit):
    items = array(v, limit)
    require(all(type(s) is str for s in items))
    return items


def load_problem(pr):
    keys(pr, {"model", "measurements", "epsilon", "box"}, {"target", "noise"})
    md = pr["model"]
    keys(md, {"states", "params", "rhs", "initial", "observables"})
    states = [ident(s) for s in strings(md["states"], LIMITS["states"])]
    params = [ident(p) for p in array(md["params"], LIMITS["params"], nonempty=False)]
    require(len(set(states + params)) == len(states) + len(params))
    rhs = strings(md["rhs"], LIMITS["states"])
    initial = strings(md["initial"], LIMITS["states"])
    require(len(rhs) == len(states) and len(initial) == len(states))
    obs = md["observables"]
    require(type(obs) is dict and 0 < len(obs) <= 1000
            and all(type(k) is str and k and type(v) is str for k, v in obs.items()))
    full = ["t", *states, *params]
    f = [to_poly(parse(r), full) for r in rhs]
    u0 = [to_poly(parse(v), params) for v in initial]
    observables = {}
    for name, text in obs.items():
        p = to_poly(parse(text), states)
        require(all(sum(e) <= 1 for e in p))         # affine in the states
        observables[name] = p
    meas = array(pr["measurements"], LIMITS["measurements"])
    rows = []
    for row in meas:
        require(type(row) is list and len(row) == 3 and type(row[1]) is str)
        t, y = rational(row[0]), rational(row[2])
        require(t >= 0 and row[1] in observables)
        rows.append((t, row[1], y))
    eps = rational(pr["epsilon"])
    require(eps > 0)
    box = [array(b, 2) for b in array(pr["box"], LIMITS["params"], nonempty=False)]
    require(all(len(b) == 2 for b in box) and len(box) == len(params))
    box = [(rational(a), rational(b)) for a, b in box]
    require(all(a <= b for a, b in box))
    target = pr.get("target", 0)
    require(type(target) is int and 0 <= target < len(params))
    noise = None
    if "noise" in pr:
        noise = [rational(v) for v in array(pr["noise"], len(rows))]
        require(len(noise) == len(rows) and all(v > 0 for v in noise))
    return dict(states=states, params=params, f=f, u0=u0, observables=observables,
                meas=rows, eps=eps, box=box, target=target, noise=noise, full=full)


def load_witness(obj, n, nparams):
    keys(obj, {"theta", "breaks", "pieces", "delta"}, {"scales"})
    theta = [rational(v) for v in array(obj["theta"], LIMITS["params"], nonempty=False)]
    require(len(theta) == nparams)
    breaks = [rational(b) for b in array(obj["breaks"], LIMITS["segments"] + 1)]
    pieces = array(obj["pieces"], LIMITS["segments"])
    segs = []
    for seg in pieces:
        require(type(seg) is list and len(seg) == n)
        segs.append([[rational(c) for c in array(q, LIMITS["degree"] + 1)] for q in seg])
    delta = rational(obj["delta"])
    scales = [rational(v) for v in array(obj["scales"], n)] if "scales" in obj else [Q(1)] * n
    require(len(breaks) >= 2 and breaks[0] == 0
            and all(breaks[i] < breaks[i + 1] for i in range(len(breaks) - 1))
            and len(segs) == len(breaks) - 1 and delta > 0
            and len(scales) == n and all(w > 0 for w in scales))
    return dict(theta=theta, breaks=breaks, pieces=segs, delta=delta, scales=scales)


def segment_bounds(f, jac, b0, h, ps, delta, w, cells):
    """rho >= sup |p' - F|_w and mu >= sup log-norm of the weighted Jacobian on the tube."""
    n = len(ps)
    tpoly = [b0, h]
    rho = Q(0)
    for i in range(n):
        deriv = [k * c / h for k, c in enumerate(ps[i])][1:]
        rho = max(rho, sup_abs(u_add(deriv, compose(f[i], tpoly, ps), -1), cells) / w[i])
    mu = None
    for j in range(cells):
        a, b = Q(j, cells), Q(j + 1, cells)
        box = [(b0 + h * a, b0 + h * b)]
        for i in range(n):
            lo, hi = enclose(ps[i], a, b)
            box.append((lo - delta * w[i], hi + delta * w[i]))
        for i in range(n):
            row = Q(0)
            for k in range(n):
                lo, hi = i_poly(jac[i][k], box)
                row += hi if i == k else max(-lo, hi) * w[k] / w[i]
            mu = row if mu is None else max(mu, row)
    return rho, mu


def check_witness(pr, wit, cells):
    states, n = pr["states"], len(pr["states"])
    theta, breaks, pieces = wit["theta"], wit["breaks"], wit["pieces"]
    delta, w = wit["delta"], wit["scales"]
    require(all(lo <= v <= hi for v, (lo, hi) in zip(theta, pr["box"], strict=True)))
    require(breaks[-1] >= max(t for t, _, _ in pr["meas"]))
    env = dict(zip(pr["params"], theta, strict=True))
    f = [substitute(fi, pr["full"], ["t", *states], env) for fi in pr["f"]]
    u0 = [sum((c for c in substitute(v, pr["params"], [], env).values()), Q(0))
          for v in pr["u0"]]
    jac = [[differentiate(fi, 1 + k) for k in range(n)] for fi in f]
    e = up(max(abs(pieces[0][i][0] - u0[i]) / w[i] for i in range(n)))
    starts, segrows = [], []
    for k, ps in enumerate(pieces):
        if k:
            e = up(e + max(abs(ps[i][0] - sum(pieces[k - 1][i], Q(0))) / w[i]
                           for i in range(n)))
        b0, h = breaks[k], breaks[k + 1] - breaks[k]
        rho, mu = (up(v) for v in segment_bounds(f, jac, b0, h, ps, delta, w, cells))
        mup = max(mu, Q(0))
        segrows.append({"rho": rho, "mu": mu, "entry_error": e})
        if mup * h >= 1 or not (e + rho * h) / (1 - mup * h) < delta:
            return dict(verdict="INCONCLUSIVE", segments=segrows, theta=theta)
        starts.append((e, rho, mu))
        e = up(e / (1 - mu * h) + rho * h / (1 - mup * h))
    inside, outside, rows = True, False, []
    for idx, (t, name, y) in enumerate(pr["meas"]):
        k = next(i for i in range(len(breaks) - 1) if breaks[i] <= t <= breaks[i + 1])
        s = t - breaks[k]
        e0, rho, mu = starts[k]
        bound = e0 / (1 - mu * s) + rho * s / (1 - max(mu, Q(0)) * s)
        tau = s / (breaks[k + 1] - breaks[k])
        obs = pr["observables"][name]
        val = sum((c * (u_eval(pieces[k][e.index(1)], tau) if any(e) else 1)
                   for e, c in obs.items()), Q(0))
        weight = sum((abs(c) * w[e.index(1)] for e, c in obs.items() if any(e)), Q(0))
        dev, err = abs(val - y), weight * bound
        eps = pr["eps"] if pr["noise"] is None else pr["noise"][idx]
        inside = inside and dev + err <= eps
        outside = outside or dev - err > eps
        rows.append({"deviation": dev, "error_bound": err})
    verdict = "INVALID" if outside else "VALID" if inside else "INCONCLUSIVE"
    return dict(verdict=verdict, segments=segrows, measurements=rows, theta=theta)


def check(obj, cells):
    kind = obj["kind"]
    keys(obj, {"format", "version", "kind", "problem", "witnesses"} |
         ({"claim"} if kind == "pair_ode" else set()), {"provenance"})
    require(obj["format"] == "twindex-certificate" and type(obj["version"]) is int
            and obj["version"] == 2 and type(obj.get("provenance", {})) is dict)
    pr = load_problem(obj["problem"])
    need = 1 if kind == "witness_ode" else 2
    require(type(obj["witnesses"]) is list and len(obj["witnesses"]) == need)
    wits = [load_witness(wobj, len(pr["states"]), len(pr["params"])) for wobj in obj["witnesses"]]
    if kind == "pair_ode":
        keys(obj["claim"], {"gap"}, {"target_expr"})
        gap = rational(obj["claim"]["gap"])
        require(gap >= 0)
        expr = obj["claim"].get("target_expr")
        if expr is None:
            k = pr["target"]
            actual = abs(wits[0]["theta"][k] - wits[1]["theta"][k])
        else:
            require(type(expr) is str and len(expr) <= 2000)
            tree = parse(expr)
            q = [value(tree, dict(zip(pr["params"], wt["theta"], strict=True))) for wt in wits]
            actual = abs(q[0] - q[1])
        require(gap <= actual)
    reports = [check_witness(pr, wt, cells) for wt in wits]
    if kind == "witness_ode":
        return reports[0]
    verdict = next((v for v in ("INVALID", "INCONCLUSIVE")
                    if any(r["verdict"] == v for r in reports)), "VALID")
    return dict(verdict=verdict, witnesses=reports, actual_gap=actual)
