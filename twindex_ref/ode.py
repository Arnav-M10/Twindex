"""Independent replay of polynomial ODE ``witness_ode`` / ``pair_ode`` certificates.

Implements THEORY section 7.3 (Theorem 11, tube validation) from the statement,
without production code. See README.md, "Polynomial ODE reference", for the
implementation choices that differ from ``twindex.ode``.

Elementary right-hand sides (``exp``, ``sin``, ``cos``, division by any
expression, negative integer powers) are polynomialized from THEORY section 7.4
(Theorem 12) in ``lift``; their irrational initial values are enclosed by this
module's own series bounds. Anything the parser does not accept is UNSUPPORTED.
"""

import keyword
import re
from fractions import Fraction as Q
from math import comb, gcd, lcm

from twindex_ref import Malformed, keys, rational, require

LIMITS = {"states": 50, "params": 200, "segments": 2000, "degree": 120,
          "measurements": 100000}
MAX_POWER = 64            # largest polynomial exponent (and total degree) accepted
MAX_TOKENS = 1000         # conservative: production caps syntax nodes at 5000
MAX_BITS = 16384          # derived-target value size cap, as in the contract
ROUND = 1 << 128          # upward rounding grid for propagated bounds (sound)


MAX_POWER_BITS = 1 << 16   # cap on the coefficient size a power may produce


def coefficient_bits(p):
    return max((c.numerator.bit_length() + c.denominator.bit_length()
                for c in p.values()), default=0)


class Unsupported(Exception):
    """Outside this reference's subset; never counted as a verdict."""


# -- expressions: own tokenizer and recursive-descent parser (no ``ast``) ------------
_TOKEN = re.compile(r" *(?:(?P<num>(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)"
                    r"|(?P<name>[A-Za-z_][A-Za-z0-9_]*)|(?P<op>\*\*|[-+*/()]))")


def tokens(text):
    if type(text) is not str or len(text) > 20000:
        raise Unsupported("expression")
    out, pos, text = [], 0, text.rstrip(" ")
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
                if v not in ("exp", "sin", "cos"):
                    raise Unsupported("function call")
                take()
                inner = expr()
                take("op", ")")
                return ("call", v, inner)
            return ("var", v)
        take("op", "(")
        inner = expr()
        take("op", ")")
        return inner

    def power():
        base = atom()
        if peek() == ("op", "**"):
            take()
            wrapped = peek() == ("op", "(")       # x**(-1), as SBML import writes it
            if wrapped:
                take()
            sign = 1
            if peek() == ("op", "-"):
                take()
                sign = -1
            v = take("num")
            if not v.isdigit() or (v[0] == "0" and int(v)):
                raise Unsupported("exponent")
            if wrapped:
                take("op", ")")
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
        if tag == "call":
            raise Unsupported("function in a polynomial")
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
            if coefficient_bits(base) * node[2] > MAX_POWER_BITS:
                raise Unsupported("constant too large")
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
        if tag == "call":
            raise Malformed("functions are not rational")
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


def enclose(p, a, b):
    """Rigorous [lo, hi] for p on [a, b] by the centred form p(m) +/- sum |c_k| r^k.

    In integers: with p = sum n_i x^i / den, m = u / v and r = s / v, the numbers c_k v^k are
    those of sum n_i v^(d-i) (u + y)^i in powers of y, over den v^d; and r^k = s^k / v^k.
    """
    if not p:
        return Q(0), Q(0)
    m, r = (a + b) / 2, (b - a) / 2
    v = lcm(m.denominator, r.denominator)
    u, s = int(m * v), int(r * v)
    den = lcm(*(c.denominator for c in p))
    ints, scale = [], 1
    for c in reversed(p):
        ints.append(c.numerator * (den // c.denominator) * scale)
        scale *= v
    den *= scale // v
    top = len(ints)                                    # highest power first
    for stop in range(top, 1, -1):
        for k in range(1, stop):
            ints[k] += ints[k - 1] * u
    spread, power = 0, 1
    for c in reversed(ints[:-1]):
        power *= s
        spread += abs(c) * power
    return Q(ints[-1] - spread, den), Q(ints[-1] + spread, den)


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


# -- Theorem 12: polynomialization, and enclosures of exp, sin, cos ------------------
GRID = 1 << 192
MAX_LIFTED = 50


def down_g(q):
    return Q((q.numerator * GRID) // q.denominator, GRID)


def up_g(q):
    return Q(-((-q.numerator * GRID) // q.denominator), GRID)


def exp_bounds(x):
    """lo <= exp(x) <= hi. Positive series for x >= 0 with a geometric tail bound;
    exp(x) = 1/exp(-x) for x < 0."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return down_g(1 / hi), up_g(1 / lo)
    total, term, k = Q(0), Q(1), 0          # term = x**k / k!
    while True:
        total += term
        k += 1
        term = term * x / k
        if k > 2 * x + 2 and term < Q(1, 1 << 200):
            break
    # sum_{j>=k} x^j/j! <= term * sum_i (x/(k+1))^i = term / (1 - x/(k+1)).
    return down_g(total), up_g(total + term / (1 - x / (k + 1)))


def trig_bounds(x, kind):
    """Alternating series: once |a_n| decreases, the error is at most the next term."""
    start = 1 if kind == "sin" else 0
    total, n = Q(0), start
    term = x if start else Q(1)             # a_n = (-1)^j x^n / n!, n = 2j + start
    sign = 1
    while True:
        total += sign * term
        term = term * x * x / ((n + 1) * (n + 2))
        n += 2
        sign = -sign
        if n > abs(x) + 1 and abs(term) < Q(1, 1 << 200):
            break
    lo, hi = down_g(total - abs(term)), up_g(total + abs(term))
    return max(lo, Q(-1)), min(hi, Q(1))


class Undecided(Exception):
    """An initial value cannot be enclosed: INCONCLUSIVE, never a disproof."""


def atom_interval(kind, x):
    lo, hi = x
    if kind == "inv":
        require(not (lo == hi == 0))                 # undefined at t = 0: INVALID
        if lo <= 0 <= hi:
            raise Undecided("denominator may vanish")
        return (1 / lo, 1 / lo) if lo == hi else (down_g(1 / hi), up_g(1 / lo))
    if max(abs(lo), abs(hi)) > 64:
        raise Undecided("argument out of range")
    if kind == "exp":                                # increasing
        return exp_bounds(lo)[0], exp_bounds(hi)[1]
    mid, rad = (lo + hi) / 2, (hi - lo) / 2          # |sin'|, |cos'| <= 1
    m = trig_bounds(mid, kind)
    return max(m[0] - rad, Q(-1)), min(m[1] + rad, Q(1))


def lift(trees, states, params):
    """Return (aux, derived, rhs polys, atom list) over t, states, aux, params, derived.

    Atoms are created innermost first, left to right, deduplicated by argument
    structure; sin and cos of one argument are created together (sin first).
    A reciprocal of a parameter-only expression is a derived constant 1/D(theta).
    """
    aux, kinds, args = [], {}, {}
    derived, dargs = [], {}
    by_key = {}
    dynamic_names = {"t", *states}

    def has_var(n):
        return n[0] == "var" or any(has_var(c) for c in n[1:] if type(c) is tuple)

    def dynamic(n):
        if n[0] == "var":
            return n[1] in dynamic_names
        return any(dynamic(c) for c in n[1:] if type(c) is tuple)

    def atom(kind, arg):
        if kind == "inv" and not dynamic(arg):
            key = ("const", arg)
            if key not in by_key:
                by_key[key] = f"~d{len(derived)}"
                derived.append(by_key[key])
                dargs[by_key[key]] = arg
            return ("var", by_key[key])
        for k in (("sin", "cos") if kind in ("sin", "cos") else (kind,)):
            if (k, arg) not in by_key:
                name = f"~{k}{len(aux)}"
                by_key[(k, arg)] = name
                aux.append(name)
                kinds[name], args[name] = k, arg
                dynamic_names.add(name)
        if len(states) + len(aux) > MAX_LIFTED:
            raise Unsupported("too many lifted states")
        return ("var", by_key[(kind, arg)])

    def norm(n):
        tag = n[0]
        if tag in ("num", "var"):
            return n
        if tag == "call":
            return atom(n[1], norm(n[2]))
        if tag == "pow":
            inner = norm(n[1])
            if abs(n[2]) > 64:
                raise Unsupported("exponent range")
            if n[2] >= 0:
                return ("pow", inner, n[2])
            if not has_var(inner):
                return ("pow", ("/", ("num", Q(1)), inner), -n[2])
            return ("pow", atom("inv", inner), -n[2])
        if tag == "/":
            num, den = norm(n[1]), norm(n[2])
            return ("/", num, den) if not has_var(den) else ("*", num, atom("inv", den))
        if tag == "neg":
            return ("neg", norm(n[1]))
        return (tag, norm(n[1]), norm(n[2]))

    normalized = [norm(t) for t in trees]
    names = ["t", *states, *aux, *params, *derived]
    f = {s: to_poly(n, names) for s, n in zip(states, normalized, strict=True)}
    for name in aux:                     # creation order: arguments use earlier atoms only
        g = to_poly(args[name], names)
        gdot = differentiate(g, 0)
        for x in (*states, *aux):
            dg = differentiate(g, names.index(x))
            if dg:
                gdot = m_add(gdot, m_mul(dg, f[x]))
        z = {tuple(int(v == name) for v in names): Q(1)}
        kind = kinds[name]
        if kind == "inv":
            f[name] = {e: -c for e, c in m_mul(m_mul(z, z), gdot).items()}
        elif kind == "exp":
            f[name] = m_mul(z, gdot)
        else:
            other = by_key[("cos" if kind == "sin" else "sin", args[name])]
            w = {tuple(int(v == other) for v in names): Q(1)}
            f[name] = m_mul(w, gdot) if kind == "sin" else {
                e: -c for e, c in m_mul(w, gdot).items()}
    atoms = [(name, kinds[name], to_poly(args[name], names)) for name in aux]
    dpolys = [(name, to_poly(dargs[name], names)) for name in derived]
    return aux, derived, [f[x] for x in (*states, *aux)], atoms, dpolys, names


# -- THEORY 7.5: exact quotients F_i = N_i / D_i for rational right-hand sides -------
class NotRational(Exception):
    """The tree uses exp, sin or cos: the direct rational mode does not apply."""


def has_call(tree):
    return tree[0] == "call" or any(has_call(c) for c in tree[1:] if type(c) is tuple)


def quotient(tree, names):
    """(N, D) with value(tree) = N/D wherever D != 0, by the section 7.5 rules.

    Not reduced. Built bottom-up with this module's sparse polynomials; a
    leaf is (leaf, 1). Exponent range and degree caps raise Unsupported.
    """
    one = {(0,) * len(names): Q(1)}

    def power(p, k):
        if coefficient_bits(p) * k > MAX_POWER_BITS:
            raise Unsupported("constant too large")
        out = one
        for _ in range(k):
            out = m_mul(out, p)
        return out

    def go(node):
        tag = node[0]
        if tag == "call":
            raise NotRational(node[1])
        if tag in ("num", "var"):
            return to_poly(node, names), one
        if tag == "neg":
            a, b = go(node[1])
            return {e: -c for e, c in a.items()}, b
        if tag == "pow":
            a, b = go(node[1])
            k = node[2]
            if abs(k) > MAX_POWER:
                raise Unsupported("exponent range")
            if k < 0:     # (a/b)^(-k) = b^k / a^k, valid only where b != 0
                if b == one:
                    return power(b, -k), power(a, -k)
                return power(b, 1 - k), m_mul(power(a, -k), b)   # keep b in D
            if k == 0 and b != one:   # (a/b)^0 = 1 only where b != 0: b/b
                return b, b
            return power(a, k), power(b, k)
        a, b = go(node[1])
        c, d = go(node[2])
        if tag in ("+", "-"):
            sign = 1 if tag == "+" else -1
            if b == d:
                return m_add(a, c, sign), b
            return m_add(m_mul(a, d), m_mul(c, b), sign), m_mul(b, d)
        if tag == "*":
            return m_mul(a, c), m_mul(b, d)
        # '/': (a/b)/(c/d) = ad/(bc), valid only where d != 0 as well; keep d
        # in the denominator so the tube's strict-sign check on D covers it.
        if d == one:
            return m_mul(a, d), m_mul(b, c)
        return m_mul(m_mul(a, d), d), m_mul(m_mul(b, c), d)

    return go(tree)


# -- certificate ---------------------------------------------------------------------
def ident(name):
    require(type(name) is str and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name) is not None
            and not keyword.iskeyword(name) and name != "t"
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
    trees = [parse(r) for r in rhs]
    quotients = None
    try:
        f = [to_poly(tree, full) for tree in trees]
        lifted = None
    except Unsupported:
        if not any(has_call(tree) for tree in trees):
            # Rational but not polynomial (THEORY 7.5). A degree overflow here only
            # matters for a witness that asks for the direct mode.
            try:
                quotients = [quotient(tree, full) for tree in trees]
            except Unsupported as exc:
                quotients = exc
        user_names = full
        lifted = lift(trees, states, params)
        f = lifted[2]
        full = lifted[5]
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
    all_states = states + (lifted[0] if lifted else [])
    if quotients is not None and len(all_states) == len(states):
        quotients = None      # lifting added no state: the counts cannot tell modes apart
    return dict(states=states, all_states=all_states, params=params, f=f, u0=u0,
                observables=observables, meas=rows, eps=eps, box=box, target=target,
                noise=noise, full=full, lifted=lifted, rational=quotients,
                user_names=user_names if quotients is not None else None)


def specialise(pr, theta):
    """Right-hand sides over (t, all states) and initial enclosures for fixed theta."""
    env = dict(zip(pr["params"], theta, strict=True))
    u0 = {s: sum(substitute(v, pr["params"], [], env).values(), Q(0))
          for s, v in zip(pr["states"], pr["u0"], strict=True)}
    enclosure = [(u0[s], u0[s]) for s in pr["states"]]
    if pr["lifted"]:
        aux, derived, _, atoms, dpolys, names = pr["lifted"]
        for name, d in dpolys:              # exact constants 1/D(theta), in order
            value = sum(substitute(d, names, [], env).values(), Q(0))
            require(value != 0)
            env[name] = 1 / value
        box = {"t": (Q(0), Q(0)), **{s: (v, v) for s, v in u0.items()},
               **{k: (v, v) for k, v in env.items()}}
        for name, kind, arg in atoms:
            box[name] = atom_interval(kind, i_poly(arg, [box.get(v, (Q(0), Q(0)))
                                                         for v in names]))
            enclosure.append(box[name])
    keep = ["t", *pr["all_states"]]
    f = [substitute(fi, pr["full"], keep, env) for fi in pr["f"]]
    return f, enclosure


def load_witness(obj, n, nparams):
    require(type(obj) is dict)
    if "frame" in obj:               # a frame with constant radii replaces delta and scales
        keys(obj, {"theta", "breaks", "pieces", "frame", "radius"}, {"decay"})
        out = load_witness({k: obj[k] for k in ("theta", "breaks", "pieces")} | {"delta": "1"},
                           n, nparams)
        rows = array(obj["frame"], LIMITS["segments"])
        require(len(rows) == len(out["pieces"]))
        frame = []
        for seg in rows:
            require(type(seg) is list and len(seg) == n)
            frame.append([[[rational(c) for c in array(q, LIMITS["degree"] + 1)]
                           for q in array(row, n)] for row in seg])
            require(all(len(row) == n for row in frame[-1]))
        radius = [rational(v) for v in array(obj["radius"], n)]
        decay = [rational(v) for v in array(obj["decay"], n)] if "decay" in obj else [Q(0)] * n
        require(len(radius) == n and len(decay) == n and all(v > 0 for v in radius)
                and all(v >= 0 for v in decay))
        return {**out, "frame": frame, "radius": radius, "decay": decay}
    if "envelope" in obj:            # a stored error bound replaces delta and scales
        keys(obj, {"theta", "breaks", "pieces", "envelope"})
        plain = {k: v for k, v in obj.items() if k != "envelope"}
        out = load_witness({**plain, "delta": "1"}, n, nparams)
        bars = load_witness({**plain, "delta": "1", "pieces": obj["envelope"]}, n, nparams)
        return {**out, "envelope": bars["pieces"]}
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


class Tracked:
    """A polynomial G(t, v) with its state gradient, for two tube enclosures."""

    def __init__(self, poly, n):
        self.poly = poly
        self.grad = [differentiate(poly, 1 + k) for k in range(n)]


def tube_interval(g, composed, box, a, b, delta, w):
    """[lo, hi] containing G(t, v) for t in the cell and every |v_k - p_k(t)| <= delta w_k.

    Two sound enclosures, intersected: natural interval evaluation on the box,
    and the mean-value form G(t, p(t)) + sum_k dG/dv_k(t, xi) (v_k - p_k(t)),
    where xi lies on the segment from p(t) to v, inside the (convex in v) tube,
    hence inside the box. G(t, p(t)) is the exact composition in tau, enclosed
    on the cell by the centred form.
    """
    lo1, hi1 = i_poly(g.poly, box)
    lo2, hi2 = enclose(composed, a, b) if composed else (Q(0), Q(0))
    for k, dg in enumerate(g.grad):
        if dg:
            dlo, dhi = i_poly(dg, box)
            spread = max(-dlo, dhi) * delta * w[k]
            lo2, hi2 = lo2 - spread, hi2 + spread
    return max(lo1, lo2), min(hi1, hi2)


def rational_segment_bounds(nd, b0, h, ps, delta, w, cells):
    """THEORY Theorem 13 bounds (rho, mu) on one segment, or None if some D_i is not
    proved of one strict sign on the tube (the segment is undecided).

    ``nd`` holds, per component i, (N_i, D_i, [P_i1 .. P_in]) as Tracked polynomials
    over (t, user states). L, U are taken per cell (a cover of the segment's tube),
    which is at least as tight as one L, U per segment and equally sound.
    """
    n = len(ps)
    tpoly = [b0, h]
    comp = {}

    def composed(g):
        if id(g) not in comp:
            comp[id(g)] = compose(g.poly, tpoly, ps)
        return comp[id(g)]

    resid = []
    for i, (num, den, _) in enumerate(nd):
        deriv = [k * c / h for k, c in enumerate(ps[i])][1:]
        resid.append(u_add(u_mul(deriv, composed(den)), composed(num), -1))
    rho, mu, signs = Q(0), None, [None] * n
    for j in range(cells):
        a, b = Q(j, cells), Q(j + 1, cells)
        box = [(b0 + h * a, b0 + h * b)]
        for i in range(n):
            lo, hi = enclose(ps[i], a, b)
            box.append((lo - delta * w[i], hi + delta * w[i]))
        for i, (_, den, prow) in enumerate(nd):
            dlo, dhi = tube_interval(den, composed(den), box, a, b, delta, w)
            sign = 1 if dlo > 0 else -1 if dhi < 0 else None
            if sign is None or signs[i] not in (None, sign):
                return None
            signs[i] = sign
            low, high = (dlo, dhi) if sign > 0 else (-dhi, -dlo)
            # (2): |p_i' - N_i/D_i| = |p_i' D_i - N_i| / |D_i| at the candidate.
            if resid[i]:
                rlo, rhi = enclose(resid[i], a, b)
                rho = max(rho, max(-rlo, rhi) / (low * w[i]))
            # (3): P_ij / D_i^2 with D_i^2 in [low^2, high^2]; P is sign-invariant.
            row = Q(0)
            for k, pij in enumerate(prow):
                if not pij.poly:
                    continue
                plo, phi = tube_interval(pij, composed(pij), box, a, b, delta, w)
                if k == i:
                    row += phi / low ** 2 if phi > 0 else phi / high ** 2
                else:
                    row += max(-plo, phi) / low ** 2 * w[k] / w[i]
            mu = row if mu is None else max(mu, row)
    return rho, mu


def specialise_rational(pr, theta):
    """(N_i, D_i, P_i.) over (t, user states) for fixed theta, and the exact u(0)."""
    env = dict(zip(pr["params"], theta, strict=True))
    keep = ["t", *pr["states"]]
    n = len(pr["states"])
    nd = []
    for num, den in pr["rational"]:
        num = substitute(num, pr["user_names"], keep, env)
        den = substitute(den, pr["user_names"], keep, env)
        prow = [m_add(m_mul(differentiate(num, 1 + k), den),
                      m_mul(num, differentiate(den, 1 + k)), -1) for k in range(n)]
        nd.append((Tracked(num, n), Tracked(den, n), [Tracked(p, n) for p in prow]))
    u0 = [sum(substitute(v, pr["params"], [], env).values(), Q(0)) for v in pr["u0"]]
    return nd, [(v, v) for v in u0]


def check_witness(pr, wit, cells, direct=False):
    """Theorem 11 (or, with ``direct``, Theorem 13 on the user's states)."""
    n = len(pr["states"] if direct else pr["all_states"])
    theta, breaks, pieces = wit["theta"], wit["breaks"], wit["pieces"]
    delta, w = wit["delta"], wit["scales"]
    require(all(lo <= v <= hi for v, (lo, hi) in zip(theta, pr["box"], strict=True)))
    require(breaks[-1] >= max(t for t, _, _ in pr["meas"]))
    if direct:
        nd, u0 = specialise_rational(pr, theta)

        def bounds(b0, h, ps, c):
            return rational_segment_bounds(nd, b0, h, ps, delta, w, c)
    else:
        try:
            f, u0 = specialise(pr, theta)
        except Undecided:
            return dict(verdict="INCONCLUSIVE", segments=[], theta=theta)
        jac = [[differentiate(fi, 1 + k) for k in range(n)] for fi in f]

        def bounds(b0, h, ps, c):
            return segment_bounds(f, jac, b0, h, ps, delta, w, c)
    radius = wit.get("radius")
    if radius:
        if direct:
            raise Unsupported("a frame for a candidate of the user's states only")
        if not frame_tube(f, breaks, pieces, wit["frame"], radius, wit["decay"], u0, cells):
            return dict(verdict="INCONCLUSIVE", segments=[], theta=theta)
    bars = wit.get("envelope")
    if bars:
        proved = point_envelope([nd_i[0].poly for nd_i in nd] if direct else f,
                                [nd_i[1].poly for nd_i in nd] if direct else None,
                                breaks, pieces, bars, u0, cells)
        if not proved:
            return dict(verdict="INCONCLUSIVE", segments=[], theta=theta)
    # An interval initial value charges its farther endpoint (THEORY 7.4).
    e = up(max(max(abs(pieces[0][i][0] - lo), abs(pieces[0][i][0] - hi)) / w[i]
               for i, (lo, hi) in enumerate(u0)))
    starts, segrows = [], []
    for k, ps in enumerate(pieces if not bars and not radius else []):
        if k:
            e = up(e + max(abs(ps[i][0] - sum(pieces[k - 1][i], Q(0))) / w[i]
                           for i in range(n)))
        b0, h = breaks[k], breaks[k + 1] - breaks[k]
        # Direct mode refines the cell grid (x4, twice) when the first try fails;
        # every grid gives sound bounds, so the first that closes is used.
        for c in (cells, 4 * cells, 16 * cells) if direct else (cells,):
            got = bounds(b0, h, ps, c)
            if got is None:
                row = {"entry_error": e, "undecided": "denominator sign"}
                continue
            rho, mu = (up(v) for v in got)
            mup = max(mu, Q(0))
            row = {"rho": rho, "mu": mu, "entry_error": e}
            if mup * h < 1 and (e + rho * h) / (1 - mup * h) < delta:
                break
        else:
            segrows.append(row)               # tube not closed, or a D_i may vanish
            return dict(verdict="INCONCLUSIVE", segments=segrows, theta=theta)
        segrows.append(row)
        starts.append((e, rho, mu))
        e = up(e / (1 - mu * h) + rho * h / (1 - mup * h))
    inside, outside, rows = True, False, []
    for idx, (t, name, y) in enumerate(pr["meas"]):
        k = next(i for i in range(len(breaks) - 1) if breaks[i] <= t <= breaks[i + 1])
        s = t - breaks[k]
        tau = s / (breaks[k + 1] - breaks[k])
        obs = pr["observables"][name]
        val = sum((c * (u_eval(pieces[k][e.index(1)], tau) if any(e) else 1)
                   for e, c in obs.items()), Q(0))
        if radius:
            err = sum((abs(c) * radius[e.index(1)] for e, c in obs.items() if any(e)), Q(0))
        elif bars:
            err = sum((abs(c) * u_eval(bars[k][e.index(1)], tau)
                       for e, c in obs.items() if any(e)), Q(0))
        else:
            e0, rho, mu = starts[k]
            bound = e0 / (1 - mu * s) + rho * s / (1 - max(mu, Q(0)) * s)
            err = bound * sum((abs(c) * w[e.index(1)] for e, c in obs.items() if any(e)), Q(0))
        dev = abs(val - y)
        eps = pr["eps"] if pr["noise"] is None else pr["noise"][idx]
        inside = inside and dev + err <= eps
        outside = outside or dev - err > eps
        rows.append({"deviation": dev, "error_bound": err})
    verdict = "INVALID" if outside else "VALID" if inside else "INCONCLUSIVE"
    return dict(verdict=verdict, segments=segrows, measurements=rows, theta=theta)


def solve_columns(a):
    """Inverse of a square rational matrix, or None: one unit right-hand side at a time."""
    n = len(a)
    inverse = [[Q(0)] * n for _ in range(n)]
    for col in range(n):
        rows = [list(r) + [Q(int(i == col))] for i, r in enumerate(a)]
        for i in range(n):
            pivot = next((j for j in range(i, n) if rows[j][i]), None)
            if pivot is None:
                return None
            rows[i], rows[pivot] = rows[pivot], rows[i]
            for j in range(i + 1, n):
                if rows[j][i]:
                    factor = rows[j][i] / rows[i][i]
                    rows[j] = [x - factor * y for x, y in zip(rows[j], rows[i], strict=True)]
        for i in reversed(range(n)):
            known = sum((rows[i][j] * inverse[j][col] for j in range(i + 1, n)), Q(0))
            inverse[i][col] = (rows[i][n] - known) / rows[i][i]
    return inverse


def frame_tube(f, breaks, pieces, frame, radius, decay, u0, cells):
    """THEORY Theorem 16: True if |u_m - p_m| < radius[m] is proved on every segment.

    With v = W (u - p) and J = -diag(decay): v' = J v + (W' + W A - J W) e + W N - W rho, where
    rho is the defect of p, A the Jacobian at p and N the second-order remainder. So each
    |v_j| grows at most by the integral of the bounds computed here. Integrals are bounded by
    sums of enclosures over ``cells`` subintervals, the remainder by interval arithmetic.
    """
    n = len(f)
    jac = [[differentiate(fi, 1 + k) for k in range(n)] for fi in f]
    hess = [[[differentiate(jac[i][a], 1 + b) for b in range(n)] for a in range(n)]
            for i in range(n)]
    grid = [(Q(c, cells), Q(c + 1, cells)) for c in range(cells)]

    def mass(p):                      # upper bound on the integral of |p| over [0, 1]
        return sum((max(abs(x) for x in enclose(p, a, b)) for a, b in grid), Q(0)) / cells

    bound = [Q(0)] * n                # |v_j| so far
    for k, ps in enumerate(pieces):
        w = frame[k]
        b0, h = breaks[k], breaks[k + 1] - breaks[k]
        if k:
            for j in range(n):
                step = sum((abs(w[j][i][0] - sum(frame[k - 1][j][i], Q(0))) * radius[i]
                            for i in range(n)), Q(0))
                shift = sum((w[j][i][0] * (ps[i][0] - sum(pieces[k - 1][i], Q(0)))
                             for i in range(n)), Q(0))
                bound[j] += step + abs(shift)
        else:
            first = [max(abs(ps[i][0] - x) for x in u0[i]) for i in range(n)]
            bound = [sum((abs(w[j][i][0]) * first[i] for i in range(n)), Q(0)) for j in range(n)]
        rho = [u_add([m * c / h for m, c in enumerate(ps[i])][1:], compose(f[i], [b0, h], ps), -1)
               for i in range(n)]
        at_p = [[compose(jac[i][c], [b0, h], ps) for c in range(n)] for i in range(n)]
        # Second-order remainder on the tube, state by state, without the frame.
        box = [(b0, b0 + h)]
        for i in range(n):
            lo, hi = enclose(ps[i], Q(0), Q(1))
            box.append((lo - radius[i], hi + radius[i]))
        rest = []
        for i in range(n):
            total = Q(0)
            for a in range(n):
                for b in range(n):
                    if hess[i][a][b]:
                        total += (max(abs(x) for x in i_poly(hess[i][a][b], box))
                                  * radius[a] * radius[b])
            rest.append(total / 2)
        for j in range(n):
            gain = Q(0)
            lead = []
            for i in range(n):
                lead = u_add(lead, u_mul(w[j][i], rho[i]))
            gain += mass(lead)
            for col in range(n):
                res = [m * c / h for m, c in enumerate(w[j][col])][1:]
                res = u_add(res, [decay[j] * c for c in w[j][col]])
                for i in range(n):
                    res = u_add(res, u_mul(w[j][i], at_p[i][col]))
                gain += mass(res) * radius[col]
            for i in range(n):
                if rest[i]:
                    gain += sup_abs(w[j][i], cells) * rest[i]
            bound[j] = up(bound[j] + h * gain)
        # With V = W(1/2)^{-1}: e = V v + D e, D = I - V W. Let B bound |D| entrywise on the
        # segment and c = |V| b, with b the bounds on |v|. If g = c + B g has a positive
        # solution, then B g < g, so the powers of B tend to zero and
        # |e| <= c + B c + B^2 c + ... <= g.
        mid = [[u_eval(w[j][i], Q(1, 2)) for i in range(n)] for j in range(n)]
        inv = solve_columns(mid)
        if inv is None or any(not x for x in bound):
            return False
        big = [[Q(0)] * n for _ in range(n)]
        for i in range(n):
            for col in range(n):
                d = [Q(int(i == col))]
                for j in range(n):
                    d = u_add(d, [inv[i][j] * c for c in w[j][col]], -1)
                big[i][col] = up(sup_abs(d, cells))
        first = [sum((abs(inv[i][j]) * bound[j] for j in range(n)), Q(0)) for i in range(n)]
        solved = solve_columns([[int(i == j) - big[i][j] for j in range(n)] for i in range(n)])
        if solved is None:
            return False
        g = [sum((solved[i][j] * first[j] for j in range(n)), Q(0)) for i in range(n)]
        if any(not 0 < x < r for x, r in zip(g, radius, strict=True)):
            return False
    return True


def direct_mode(pr, wobj):
    """THEORY 7.5 mode selection: a rational, non-polynomial model whose lifting adds
    states, and a witness with one polynomial per user state. Anything else (and any
    malformed witness, left for ``load_witness`` to reject) keeps the lifting path."""
    if pr["rational"] is None or type(wobj) is not dict:
        return False
    pieces = wobj.get("pieces")
    if not (type(pieces) is list and pieces and type(pieces[0]) is list
            and len(pieces[0]) == len(pr["states"])):
        return False
    if isinstance(pr["rational"], Unsupported):
        raise pr["rational"]                    # the quotient exceeded our caps
    return True


def check(obj, cells):
    kind = obj["kind"]
    keys(obj, {"format", "version", "kind", "problem", "witnesses"} |
         ({"claim"} if kind == "pair_ode" else set()), {"provenance"})
    require(obj["format"] == "twindex-certificate" and type(obj["version"]) is int
            and obj["version"] == 2 and type(obj.get("provenance", {})) is dict)
    pr = load_problem(obj["problem"])
    need = 1 if kind == "witness_ode" else 2
    require(type(obj["witnesses"]) is list and len(obj["witnesses"]) == need)
    modes = [direct_mode(pr, wobj) for wobj in obj["witnesses"]]
    wits = [load_witness(wobj, len(pr["states"] if d else pr["all_states"]),
                         len(pr["params"]))
            for wobj, d in zip(obj["witnesses"], modes, strict=True)]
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
    reports = [check_witness(pr, wt, cells, d) for wt, d in zip(wits, modes, strict=True)]
    if kind == "witness_ode":
        return reports[0]
    verdict = next((v for v in ("INVALID", "INCONCLUSIVE")
                    if any(r["verdict"] == v for r in reports)), "VALID")
    return dict(verdict=verdict, witnesses=reports, actual_gap=actual)


# -- uniform-in-theta replay: box_ode and paving_ode (THEORY 7.3 over a box) ---------
MAX_EXPANSION = 20000     # s-monomials per expansion; larger boxes are INCONCLUSIVE


def expand_box(poly, names, tpoly, ps, centre, radius):
    """poly with t = tpoly(tau), states = ps(tau), parameter j = centre_j + radius_j s_j.

    Returns {s-exponent: polynomial in tau}. Names missing from ``ps``/``centre``
    (none, by construction) would be a schema error. |s_j| <= 1 on the box.
    """
    nstates, npar = len(ps), len(centre)
    zero = (0,) * npar
    out = {}
    for e, c in poly.items():
        term = {zero: [c]}
        for idx, k in enumerate(e):
            if not k:
                continue
            if idx == 0:
                base = [Q(1)]
                for _ in range(k):
                    base = u_mul(base, tpoly)
                term = {a: u_mul(p, base) for a, p in term.items()}
            elif idx <= nstates:
                base = [Q(1)]
                for _ in range(k):
                    base = u_mul(base, ps[idx - 1])
                term = {a: u_mul(p, base) for a, p in term.items()}
            else:
                j = idx - 1 - nstates
                nxt = {}
                for m in range(k + 1):
                    # binomial: (c + r s)^k = sum C(k,m) c^(k-m) r^m s^m
                    coef = Q(comb(k, m)) * centre[j] ** (k - m) * radius[j] ** m
                    if not coef:
                        continue
                    for a, p in term.items():
                        b = list(a)
                        b[j] += m
                        b = tuple(b)
                        nxt[b] = u_add(nxt.get(b, []), [coef * x for x in p])
                term = nxt
            if len(term) > MAX_EXPANSION:
                raise Undecided("uniform expansion too large")
        for a, p in term.items():
            out[a] = u_add(out.get(a, []), p)
        if len(out) > MAX_EXPANSION:
            raise Undecided("uniform expansion too large")
    return out


def family_box(poly, tpoly, ps, moves, centre, radius):
    """As expand_box, for states polynomial in the parameters: ps[i] + sum_a moves[a][i] s^a.

    Horner-free and deliberately plain: multiply out one factor at a time.
    """
    npar = len(centre)
    zero = (0,) * npar
    axis = [tuple(int(a == j) for a in range(npar)) for j in range(npar)]
    factors = [{zero: tpoly}]
    for i, p in enumerate(ps):
        factors.append({zero: p, **{a: q[i] for a, q in moves}})
    factors += [{zero: [centre[j]], axis[j]: [radius[j]]} for j in range(npar)]
    out = {}
    for e, c in poly.items():
        term = {zero: [c]}
        for factor, k in zip(factors, e, strict=True):
            for _ in range(k):
                nxt = {}
                for a, p in term.items():
                    for b, q in factor.items():
                        ab = tuple(x + y for x, y in zip(a, b, strict=True))
                        nxt[ab] = u_add(nxt.get(ab, []), u_mul(p, q))
                term = nxt
                if len(term) > MAX_EXPANSION:
                    raise Undecided("uniform expansion too large")
        for a, p in term.items():
            out[a] = u_add(out.get(a, []), p)
    return out


def total_sup(expansion, cells):
    """sup over tau in [0,1], |s| <= 1 of |sum_a p_a(tau) s^a| <= sum_a sup |p_a|."""
    return sum((sup_abs(p, cells) for p in expansion.values()), Q(0))


def box_atom(kind, x):
    """As atom_interval, but a vanishing denominator over a box is undecided, not
    a false claim: the box claim is about the set, as in production."""
    if kind == "inv" and x[0] <= 0 <= x[1]:
        raise Undecided("denominator may vanish on the box")
    return atom_interval(kind, x)


def box_parameters(pr, box):
    """Intervals for parameters and derived constants 1/D(theta), in name order."""
    intervals = list(box)
    if pr["lifted"]:
        _, derived, _, _, dpolys, names = pr["lifted"]
        env = {"t": (Q(0), Q(0))}
        env.update(zip(pr["params"], box, strict=True))
        for name, d in dpolys:
            lo, hi = i_poly(d, [env.get(v, (Q(0), Q(0))) for v in names])
            env[name] = box_atom("inv", (lo, hi))
            intervals.append(env[name])
    return intervals


def check_box(pr, box, cand, cells):
    """VALID iff every theta in box is excluded; never claims compatibility."""
    if cand.get("direct"):           # the model's own states, with rates N/D
        pr = {**pr, "all_states": pr["states"], "lifted": None, "full": pr["user_names"],
              "f": [num for num, _ in pr["rational"]], "dens": [d for _, d in pr["rational"]]}
    dens = pr.get("dens")
    n = len(pr["all_states"])
    breaks, pieces, delta, w = cand["breaks"], cand["pieces"], cand["delta"], cand["scales"]
    bars = cand.get("envelope")      # bars[k][i]: polynomial bound of |u_i - p_i| on segment k
    rest = cand.get("remainder")     # adds rest[k][i] max_j |s_j|^(order + 1) to that bound
    require(rest is None or not pr["lifted"])
    require(len(box) == len(pr["box"]) and all(
        a <= lo <= hi <= b for (lo, hi), (a, b) in zip(box, pr["box"], strict=True)))
    reach = [(Q(-1), Q(1))] * len(box)   # the box to refute, in the family's coordinates s
    if "domain" in cand:
        leaf, box = box, cand["domain"]
        require(len(box) == len(leaf))
        for j, ((lo, hi), (a, b)) in enumerate(zip(leaf, box, strict=True)):
            require(a <= lo and hi <= b)
            if a != b:
                mid, r = (a + b) / 2, (b - a) / 2
                reach[j] = ((lo - mid) / r, (hi - mid) / r)
    require(breaks[-1] >= max(t for t, _, _ in pr["meas"]))
    # The family is pieces + sum_a s^a family[a], |s_j| <= 1, s = (theta - centre) / radius.
    family = []
    for a, q in cand.get("expansion", []):
        require(len(a) == len(box))
        r = Q(1)
        for (lo, hi), x in zip(box, a, strict=True):
            r *= ((hi - lo) / 2) ** x
        family.append((a, [[[r * c for c in p] for p in ps] for ps in q]))
    try:
        intervals = box_parameters(pr, box)
        centre = [(lo + hi) / 2 for lo, hi in intervals]
        radius = [(hi - lo) / 2 for lo, hi in intervals]
        if pr["lifted"]:
            # Interval initial values for user and auxiliary states (THEORY 7.4).
            names = pr["lifted"][5]
            env = {"t": (Q(0), Q(0))}
            env.update(zip([*pr["params"], *pr["lifted"][1]], intervals, strict=True))
            u0 = []
            for s, v in zip(pr["states"], pr["u0"], strict=True):
                env[s] = i_poly(v, box)
                u0.append(env[s])
            for name, kind, arg in pr["lifted"][3]:
                env[name] = box_atom(kind, i_poly(arg, [env.get(v, (Q(0), Q(0)))
                                                             for v in names]))
                u0.append(env[name])
            start = [max(abs(pieces[0][i][0] - lo), abs(pieces[0][i][0] - hi))
                     + sum((abs(q[0][i][0]) for _, q in family), Q(0))
                     for i, (lo, hi) in enumerate(u0)]
            e = max(max(abs(pieces[0][i][0] - lo), abs(pieces[0][i][0] - hi)) / w[i]
                    for i, (lo, hi) in enumerate(u0))
            e += max(sum((abs(q[0][i][0]) for _, q in family), Q(0)) / w[i] for i in range(n))
        else:
            e, start = Q(0), []
            for i, v in enumerate(pr["u0"]):
                poly = {(0, *ex): c for ex, c in v.items()}
                ex = expand_box(poly, ["t", *pr["params"]], [Q(0)], [], centre, radius)
                zero = (0,) * len(centre)
                ex[zero] = u_add(ex.get(zero, []), [pieces[0][i][0]], -1)
                for a, q in family:
                    ex[a] = u_add(ex.get(a, []), [q[0][i][0]], -1)
                err = sum((abs(sum(p, Q(0))) if a == zero else sum(abs(x) for x in p)
                           for a, p in ex.items()), Q(0))
                e = max(e, err / w[i])
                start.append(err)
    except Undecided:
        return dict(verdict="INCONCLUSIVE", segments=[])
    order = max((sum(a) for a, _ in cand.get("expansion", [])), default=0)
    late = []                        # initial errors of an order above that of the family
    if rest:
        for i, v in enumerate(pr["u0"]):
            ex = expand_box({(0, *x): c for x, c in v.items()}, ["t", *pr["params"]], [Q(0)], [],
                            centre, radius)
            late.append(sum((abs(x) for a, p in ex.items() if sum(a) > order for x in p), Q(0)))
            start[i] -= late[i]
    e = up(e)
    rows = []

    multipliers = cand.get("weights")
    contributions = {}
    support = list(multipliers) if multipliers else None

    def misses(idx, value, bound, moves=(), errors=None, tails=None):
        # Whole-box exclusion by one datum, given the state error bound at its time.
        # moves[a][i]: largest change of state i of the candidate due to its term a.
        _, name, y = pr["meas"][idx]
        obs = pr["observables"][name]
        val = sum((c * (value[ex.index(1)] if any(ex) else 1) for ex, c in obs.items()), Q(0))
        weight = sum((abs(c) * w[ex.index(1)] for ex, c in obs.items() if any(ex)), Q(0))
        dev, err = abs(val - y), weight * bound
        if errors is not None:        # one bound per state instead of the weighted norm
            err = sum((abs(c) * errors[ex.index(1)] for ex, c in obs.items() if any(ex)), Q(0))
        if multipliers:
            if idx not in multipliers:
                return False
            tol = pr["eps"] if pr["noise"] is None else pr["noise"][idx]
            coeff = [sum((c * v[e.index(1)] for e, c in obs.items() if any(e)), Q(0))
                     for v in moves]
            contributions[idx] = (val - y, tol + err, coeff)
            if tails is not None:
                contributions[idx] += (sum((abs(c) * tails[ex.index(1)]
                                            for ex, c in obs.items() if any(ex)), Q(0)),)
            if contributions.keys() != multipliers.keys():
                return False
            if tails is not None:
                return certified_positive(multipliers, cand["slopes"], cand["relax"],
                                          contributions, [a for a, _ in family], reach)
            lhs = sum(a * contributions[i][0] for i, a in multipliers.items())
            rhs = sum(abs(a) * contributions[i][1] for i, a in multipliers.items())
            for j in range(len(family)):
                rhs += abs(sum(a * contributions[i][2][j] for i, a in multipliers.items()))
            rows.append({"weighted_margin": lhs - rhs})
            return lhs > rhs
        for move in moves:
            err += abs(sum((c * move[ex.index(1)] for ex, c in obs.items() if any(ex)), Q(0)))
        rows.append({"deviation": dev, "error_bound": err})
        return dev - err > (pr["eps"] if pr["noise"] is None else pr["noise"][idx])

    # Data at t = 0 depend on the initial state only, so no tube is needed for them.
    for idx, (t, _, _) in enumerate(pr["meas"]):
        if t == 0 and misses(idx, [p[0] for p in pieces[0]], e,
                             [[p[0] for p in q[0]] for _, q in family], start if bars else None,
                             late if rest else None):
            return dict(verdict="VALID", excluded_by=support or idx, segments=[], measurements=rows)
    names = pr["full"]
    jac = [[differentiate(fi, 1 + k) for k in range(n)] for fi in pr["f"]]
    djac = dens and [[differentiate(d, 1 + k) for k in range(n)] for d in dens]
    segrows = []
    for k, ps in enumerate(pieces):
        if bars:
            if any(bars[k][i][0] < (start[i] if not k else sum(bars[k - 1][i], Q(0))
                                   + abs(ps[i][0] - sum(pieces[k - 1][i], Q(0)))
                                   + sum((abs(q[k][i][0] - sum(q[k - 1][i], Q(0)))
                                          for _, q in family), Q(0))) for i in range(n)):
                return dict(verdict="INCONCLUSIVE", segments=segrows, measurements=rows)
            if rest and any(rest[k][i][0] < (sum(rest[k - 1][i], Q(0)) if k else late[i])
                            for i in range(n)):
                return dict(verdict="INCONCLUSIVE", segments=segrows, measurements=rows)
        elif k:
            e = up(e + max((abs(ps[i][0] - sum(pieces[k - 1][i], Q(0)))
                            + sum((abs(q[k][i][0] - sum(q[k - 1][i], Q(0)))
                                   for _, q in family), Q(0)))
                           / w[i] for i in range(n)))
        b0, h = breaks[k], breaks[k + 1] - breaks[k]
        tpoly = [b0, h]
        rho = Q(0)
        defects = []
        try:
            for i in range(n):
                if dens:
                    # Defect N - p' D of the family, multiplied out.
                    moves = [(a, q[k]) for a, q in family]
                    ex = family_box(pr["f"][i], tpoly, ps, moves, centre, radius)
                    low = family_box(dens[i], tpoly, ps, moves, centre, radius)
                    for a, q in [((0,) * len(centre), ps), *moves]:
                        rate = [m * c / h for m, c in enumerate(q[i])][1:]
                        for b, p in low.items():
                            ab = tuple(x + y for x, y in zip(a, b, strict=True))
                            ex[ab] = u_add(ex.get(ab, []), u_mul(rate, p), -1)
                    defects.append(ex)
                    continue
                if family:
                    # Derived constants (lifted models) are extra axes with power 0.
                    pad = (0,) * (len(centre) - len(box))
                    ex = family_box(pr["f"][i], tpoly, ps, [(a + pad, q[k]) for a, q in family],
                                    centre, radius)
                    for a, q in family:
                        ex[a + pad] = u_add(ex.get(a + pad, []),
                                            [m * c / h for m, c in enumerate(q[k][i])][1:], -1)
                else:
                    ex = expand_box(pr["f"][i], names, tpoly, ps, centre, radius)
                zero = (0,) * len(centre)
                deriv = [j * c / h for j, c in enumerate(ps[i])][1:]
                ex[zero] = u_add(deriv, ex.get(zero, []), -1)
                if bars:
                    defects.append(ex)
                    continue
                rho = max(rho, total_sup(ex, cells) / w[i])
        except Undecided:
            return dict(verdict="INCONCLUSIVE", segments=segrows)
        if bars:
            moves, sides = [q[k] for _, q in family], [(defects, bars[k])]
            tube = bars[k]
            if rest:                 # orders up to that of the family, then the higher ones
                tube = [u_add(p, q) for p, q in zip(bars[k], rest[k], strict=True)]
                sides = [([{a: p for a, p in d.items() if (sum(a) > order) == above}
                           for d in defects], env)
                         for above, env in ((False, bars[k]), (True, rest[k]))]
            if not all(upper_solution(jac, part, ps, moves, env, intervals, b0, h, cells,
                                      dens and (dens, djac), tube) for part, env in sides):
                return dict(verdict="INCONCLUSIVE", segments=segrows, measurements=rows)
            segrows.append({"envelope_exit": max(sum(p, Q(0)) for p in bars[k])})
            for idx, (t, _, _) in enumerate(pr["meas"]):
                if breaks[k] < t <= breaks[k + 1]:
                    x = (t - breaks[k]) / h
                    if misses(idx, [u_eval(p, x) for p in ps], Q(0),
                              [[u_eval(p, x) for p in q[k]] for _, q in family],
                              [u_eval(p, x) for p in bars[k]],
                              [u_eval(p, x) for p in rest[k]] if rest else None):
                        return dict(verdict="VALID", excluded_by=support or idx, segments=segrows,
                                    measurements=rows)
            continue
        mu = None
        for j in range(cells):
            a, b = Q(j, cells), Q(j + 1, cells)
            ibox = [(b0 + h * a, b0 + h * b)]
            for i in range(n):
                lo, hi = enclose(ps[i], a, b)
                for _, q in family:
                    far = max(abs(v) for v in enclose(q[k][i], a, b))
                    lo, hi = lo - far, hi + far
                ibox.append((lo - delta * w[i], hi + delta * w[i]))
            ibox += intervals
            for i in range(n):
                row = Q(0)
                for q in range(n):
                    lo, hi = i_poly(jac[i][q], ibox)
                    row += hi if i == q else max(-lo, hi) * w[q] / w[i]
                mu = row if mu is None else max(mu, row)
        rho, mu = up(rho), up(mu)
        mup = max(mu, Q(0))
        segrows.append({"rho": rho, "mu": mu, "entry_error": e})
        if mup * h >= 1 or not (e + rho * h) / (1 - mup * h) < delta:
            return dict(verdict="INCONCLUSIVE", segments=segrows, measurements=rows)
        # The tube is proved up to breaks[k + 1]: test the data in (breaks[k], breaks[k + 1]].
        for idx, (t, _, _) in enumerate(pr["meas"]):
            if breaks[k] < t <= breaks[k + 1]:
                s = t - breaks[k]
                if misses(idx, [u_eval(p, s / h) for p in ps],
                          e / (1 - mu * s) + rho * s / (1 - mup * s),
                          [[u_eval(p, s / h) for p in q[k]] for _, q in family]):
                    return dict(verdict="VALID", excluded_by=support or idx, segments=segrows,
                                measurements=rows)
        e = up(e / (1 - mu * h) + rho * h / (1 - mup * h))
    return dict(verdict="INCONCLUSIVE", segments=segrows, measurements=rows)


def point_envelope(f, dens, breaks, pieces, bars, u0, cells):
    """True if bars bound |u - p| on every segment, for one parameter; rates f, or f/dens."""
    n = len(f)
    jac = [[differentiate(fi, 1 + k) for k in range(n)] for fi in f]
    djac = dens and [[differentiate(d, 1 + k) for k in range(n)] for d in dens]
    for k, ps in enumerate(pieces):
        b0, h = breaks[k], breaks[k + 1] - breaks[k]
        defects = []
        for i in range(n):
            if k:
                need = sum(bars[k - 1][i], Q(0)) + abs(ps[i][0] - sum(pieces[k - 1][i], Q(0)))
            else:
                need = max(abs(ps[i][0] - v) for v in u0[i])
            if bars[k][i][0] < need:
                return False
            rate = [m * c / h for m, c in enumerate(ps[i])][1:]
            if dens:
                rate = u_mul(rate, compose(dens[i], [b0, h], ps))
            defects.append({0: u_add(rate, compose(f[i], [b0, h], ps), -1)})
        if not upper_solution(jac, defects, ps, [], bars[k], [], b0, h, cells,
                              dens and (dens, djac)):
            return False
    return True


def certified_positive(multipliers, slopes, relax, data, monomials, reach):
    """True if affine weights refute the box: sum_i (w_i + m_i.s) (residual_i - its largest
    allowed value) > 0 for all s with reach[j][0] <= s_j <= reach[j][1], a part of |s_j| <= 1,
    shown by a positive definite form in (1, s).

    Works on the coefficient tensor of the form; definiteness by leading principal minors.
    """
    size = len(relax)
    if min(relax, default=Q(0)) < 0:
        return False
    form = [[Q(0)] * (size + 1) for _ in range(size + 1)]
    # Take away relax_j (s_j - lo) (hi - s_j) >= 0, that is relax_j times
    # -s_j^2 + (lo + hi) s_j - lo hi.
    for j, (lo, hi) in enumerate(reach):
        minus = {(0, 0): -lo * hi, (0, j + 1): (lo + hi) / 2, (j + 1, 0): (lo + hi) / 2,
                 (j + 1, j + 1): Q(-1)}
        for (a, b), v in minus.items():
            form[a][b] -= relax[j] * v
    cubic = {}
    for i, w in multipliers.items():
        reach = sum((abs(v) for v in slopes[i]), Q(0))
        if reach > abs(w):
            return False
        gap, tol, coeff, tail = data[i]
        # The datum as an affine-times-polynomial product, with index 0 for the constant.
        known = [((), gap - tol if w > 0 else gap + tol)]
        known += [(tuple(j + 1 for j, x in enumerate(a) for _ in range(x)), c)
                  for a, c in zip(monomials, coeff, strict=True)]
        for index, c in known:
            for j, v in enumerate([w, *slopes[i]]):
                word = tuple(sorted(index + ((j,) if j else ())))
                if len(word) > 2:
                    cubic[word] = cubic.get(word, Q(0)) + v * c
                else:
                    a, b = ((0, 0) + word)[-2:]
                    form[a][b] += v * c / 2
                    form[b][a] += v * c / 2
        for j in range(size):
            form[j + 1][j + 1] -= (abs(w) + reach) * tail
    for word, c in cubic.items():
        even = all(word.count(j) % 2 == 0 for j in word)
        if c < 0 or not even:
            for j in word[:2]:
                form[j][j] -= abs(c) / 2
    return all(determinant([row[:k] for row in form[:k]]) > 0 for k in range(1, size + 2))


def determinant(rows):
    """Bareiss elimination on integers after clearing the denominators of each row."""
    a, scale = [], Q(1)
    for row in rows:
        den = 1
        for v in row:
            den = den * v.denominator // gcd(den, v.denominator)
        a.append([int(v * den) for v in row])
        scale /= den
    previous, sign = 1, 1
    for k in range(len(a) - 1):
        if a[k][k] == 0:
            swap = next((i for i in range(k + 1, len(a)) if a[i][k]), None)
            if swap is None:
                return Q(0)
            a[k], a[swap], sign = a[swap], a[k], -sign
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // previous
        previous = a[k][k]
    return sign * a[-1][-1] * scale


def upper_solution(jac, defects, ps, moves, env, intervals, b0, h, cells, below=None, tube=None):
    """True if env' > a_ii env_i + sum_l |a_il| env_l + |defect_i| on the whole segment.

    Interval evaluation of the Jacobian over the tube |v_i - p_i| <= env_i around the family,
    on time cells that are halved, up to six times, where the test fails.
    With ``below`` = (denominators, their Jacobian) the rates are N/D and the test is
    D env' > (N - p' D)_i env_i + ..., after a change of sign where D < 0; D may not vanish.
    ``tube`` is the radius of the tube if it is larger than env.
    """
    n = len(ps)
    tube = tube or env
    slopes = [[m * c / h for m, c in enumerate(p)][1:] for p in env]
    rates = [[[m * c / h for m, c in enumerate(q[i])][1:] for q in [ps, *moves]]
             for i in range(n)]

    def holds(a, b):
        size = [enclose(p, a, b) for p in env]
        width = [enclose(p, a, b) for p in tube]
        box = [(b0 + h * a, b0 + h * b)]
        for i in range(n):
            lo, hi = enclose(ps[i], a, b)
            far = max(width[i][1], Q(0)) + sum((max(abs(v) for v in enclose(q[i], a, b))
                                               for q in moves), Q(0))
            box.append((lo - far, hi + far))
        box += intervals
        for i in range(n):
            need, sign = Q(0), 1
            least = enclose(slopes[i], a, b)
            if below:
                size_d = i_poly(below[0][i], box)
                if size_d[0] <= 0 <= size_d[1]:
                    return False
                if size_d[1] < 0:
                    sign, size_d = -1, (-size_d[1], -size_d[0])
                least = i_mul(size_d, least)
                rlo, rhi = enclose(rates[i][0], a, b)
                far = sum((max(abs(v) for v in enclose(q, a, b)) for q in rates[i][1:]), Q(0))
                rate = (rlo - far, rhi + far)
            for m in range(n):
                lo, hi = i_poly(jac[i][m], box)
                if below:
                    dlo, dhi = i_mul(rate, i_poly(below[1][i][m], box))
                    lo, hi = lo - dhi, hi - dlo
                    if sign < 0:
                        lo, hi = -hi, -lo
                if i == m:
                    need += i_mul((lo, hi), size[i])[1]
                else:
                    need += max(-lo, hi) * max(abs(v) for v in size[m])
            least = least[0]
            if need < least:
                need += sum((max(abs(v) for v in enclose(p, a, b))
                             for p in defects[i].values()), Q(0))
            if not need < least:
                return False
        return True

    todo = [(Q(j, cells), Q(j + 1, cells), 6) for j in range(cells)]
    while todo:
        a, b, left = todo.pop()
        if not holds(a, b):
            if not left:
                return False
            todo += [(a, (a + b) / 2, left - 1), ((a + b) / 2, b, left - 1)]
    return True


def load_candidate(obj, pr):
    require(type(obj) is dict)
    if "envelope" in obj:
        graded = {"remainder", "slopes", "relax"}
        keys(obj, {"breaks", "pieces", "envelope"}, {"expansion", "weights", "domain", *graded})
        # The graded fields come together, and need weights and an expansion.
        require(not graded & set(obj) or graded | {"weights", "expansion"} <= set(obj))
        require("domain" not in obj or graded <= set(obj))
        obj = {"delta": "1", **obj}
    else:
        keys(obj, {"breaks", "pieces", "delta"}, {"scales", "sensitivities", "expansion"})
    require(not ("sensitivities" in obj and "expansion" in obj))
    plain = {k: v for k, v in obj.items()
             if k not in ("sensitivities", "expansion", "envelope", "weights", "remainder",
                          "slopes", "relax", "domain")}
    plain["theta"] = [str(lo) for lo, _ in pr["box"]]
    n, npar = len(pr["all_states"]), len(pr["params"])
    direct = "envelope" in obj and direct_mode(pr, plain)
    if direct:
        n = len(pr["states"])
    out = {**load_witness(plain, n, npar), "direct": direct}
    if "envelope" in obj:
        out["envelope"] = load_witness({**plain, "pieces": obj["envelope"]}, n, npar)["pieces"]
        if "weights" in obj:
            ws = {}
            for item in array(obj["weights"], len(pr["meas"])):
                i, raw = array(item, 2)
                require(type(i) is int and 0 <= i < len(pr["meas"]) and i not in ws)
                ws[i] = rational(raw)
                require(ws[i] != 0)
            require(bool(ws))
            out["weights"] = ws
        if "remainder" in obj:
            out["remainder"] = load_witness(
                {**plain, "pieces": obj["remainder"]}, n, npar)["pieces"]
            tilt = array(obj["slopes"], len(ws))
            require(len(tilt) == len(ws) and len(out["remainder"]) == len(out["pieces"]))
            out["slopes"] = {}
            for i, raw in zip(ws, tilt, strict=True):
                out["slopes"][i] = [rational(v) for v in array(raw, npar)]
                require(len(raw) == npar)
            out["relax"] = [rational(v) for v in array(obj["relax"], npar)]
            require(len(out["relax"]) == npar)
        if "domain" in obj:
            ends = [array(ab, 2) for ab in array(obj["domain"], npar)]
            require(len(ends) == npar and all(len(ab) == 2 for ab in ends))
            out["domain"] = [(rational(a), rational(b)) for a, b in ends]
            require(all(a <= b for a, b in out["domain"]))
        require(len(out["envelope"]) == len(out["pieces"]))
    if "sensitivities" in obj:
        # One array shaped like "pieces" per parameter, read by the same loader.
        raw = array(obj["sensitivities"], npar)
        require(len(raw) == npar)
        out["expansion"] = [(tuple(int(i == j) for i in range(npar)),
                             load_witness({**plain, "pieces": q}, n, npar)["pieces"])
                            for j, q in enumerate(raw)]
    if "expansion" in obj:
        out["expansion"] = []
        for term in array(obj["expansion"], 200):
            keys(term, {"powers", "pieces"})
            a = tuple(array(term["powers"], npar))
            require(len(a) == npar and all(type(x) is int and x >= 0 for x in a)
                    and 1 <= sum(a) <= 8 and a not in [b for b, _ in out["expansion"]])
            out["expansion"].append(
                (a, load_witness({**plain, "pieces": term["pieces"]}, n, npar)["pieces"]))
    return out


def check_bounds(obj, cells):
    kind = obj["kind"]
    fields = {"box", "candidate"} if kind == "box_ode" else {"candidates", "paving"}
    keys(obj, {"format", "version", "kind", "problem", "claim"} | fields, {"provenance"})
    require(obj["format"] == "twindex-certificate" and type(obj["version"]) is int
            and obj["version"] == 2 and type(obj.get("provenance", {})) is dict)
    pr = load_problem(obj["problem"])
    if kind == "box_ode":
        keys(obj["claim"], {"status"})
        require(obj["claim"]["status"] == "outside")
        raw = array(obj["box"], len(pr["box"]), nonempty=False)
        require(len(raw) == len(pr["box"]))
        box = [tuple(rational(v) for v in array(ab, 2)) for ab in raw]
        require(all(len(ab) == 2 and ab[0] <= ab[1] for ab in box))
        return check_box(pr, box, load_candidate(obj["candidate"], pr), cells)
    keys(obj["claim"], {"upper"})
    upper = rational(obj["claim"]["upper"])
    require(upper >= 0)
    require(type(obj["candidates"]) is list and len(obj["candidates"]) <= 10000)
    cands = [load_candidate(c, pr) for c in obj["candidates"]]
    target = pr["target"]
    retained, leaves = [], []
    stack, visited = [(obj["paving"], [tuple(ab) for ab in pr["box"]], 0)], 0
    while stack:
        node, box, level = stack.pop()
        visited += 1
        require(visited <= 200000 and level <= 200 and type(node) is dict)
        if "split" in node:
            keys(node, {"split", "at", "children"})
            axis, at = node["split"], rational(node["at"])
            require(type(axis) is int and 0 <= axis < len(box)
                    and box[axis][0] < at < box[axis][1])
            require(type(node["children"]) is list and len(node["children"]) == 2)
            lo, hi = list(box), list(box)
            lo[axis], hi[axis] = (box[axis][0], at), (at, box[axis][1])
            stack += [(node["children"][0], lo, level + 1), (node["children"][1], hi, level + 1)]
        elif node.get("status") == "unresolved":
            keys(node, {"status"})
            retained.append(box[target])
        else:
            keys(node, {"status", "candidate"})
            idx = node["candidate"]
            require(node["status"] == "outside" and type(idx) is int
                    and 0 <= idx < len(cands))
            leaves.append((box, idx))
    reports = [check_box(pr, box, cands[idx], cells) for box, idx in leaves]
    width = (max(b for _, b in retained) - min(a for a, _ in retained)) if retained else Q(0)
    result = dict(upper=width, outside_leaves=len(leaves), unresolved_leaves=len(retained),
                  hull=(min(a for a, _ in retained), max(b for _, b in retained)) if retained
                  else None, leaf_verdicts=[r["verdict"] for r in reports])
    if any(r["verdict"] != "VALID" for r in reports):
        return dict(result, verdict="INCONCLUSIVE")
    require(upper >= width)
    return dict(result, verdict="VALID")
