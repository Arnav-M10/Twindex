"""Certified polynomialization of elementary ODE right-hand sides (trusted core).

THEORY Theorem 12. Model strings may use ``+ - *``, ``/`` (by any expression),
integer powers (negative ones too), ``exp``, ``sin`` and ``cos``. Every
non-polynomial atom a(x) becomes an auxiliary state, so the lifted system is
polynomial and the existing tube theorem (Theorem 11) applies:

    reciprocal  z = 1/D      z' = -z**2 * Ddot,   z(0) = 1/D(0)
    exponential z = exp(g)   z' =  z * gdot,      z(0) = exp(g(0))
    sine/cosine s = sin(g), c = cos(g):  s' = c * gdot,  c' = -s * gdot

Here Ddot = dD/dt + sum_x dD/dx * F~_x along the lifted vector field F~. Atoms are
created innermost first, so every atom's argument only involves earlier atoms.
Irrational initial values (exp, sin, cos) are given as exact rational intervals;
the checker charges the interval to the initial error. Soundness: along any lifted
solution the invariants D*z = 1, z*exp(-g) = 1 and (s, c) = (sin g, cos g) hold
(they hold at t = 0 and are preserved: w = D z obeys w' = (Ddot) z (1 - w)), so
the original components solve the original system and D never vanishes.
"""

from __future__ import annotations

import ast
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import factorial
from typing import Any

from .mpoly import ExpressionError, MPoly, check_expression_text, syntax_hint
from .rational import parse_rational

__all__ = ["Lifted", "lift_system", "exp_interval", "sin_interval", "cos_interval",
           "UndefinedInitial", "UndecidedInitial"]


class UndefinedInitial(ExpressionError):
    """The model is undefined at t = 0 (a denominator is exactly zero): INVALID."""


class UndecidedInitial(ExpressionError):
    """The checker cannot enclose an initial value (range limit, possible zero): INCONCLUSIVE."""


MAX_NODES = 5000          # syntax-tree nodes per right-hand side
MAX_LIFTED_STATES = 50    # user states plus auxiliary states

Node = tuple[Any, ...]  # ("num", F) | ("var", name) | (op, child, ...)
Interval = tuple[Fraction, Fraction]
_FUNCS = ("exp", "sin", "cos")
_MAX_ARG = Fraction(64)
_GRID = 1 << 160


# -- exact interval enclosures of exp, sin, cos at rational points ---------------------
def _down(q: Fraction) -> Fraction:
    return Fraction((q.numerator * _GRID) // q.denominator, _GRID)


def _up(q: Fraction) -> Fraction:
    return Fraction(-((-q.numerator * _GRID) // q.denominator), _GRID)


def _series(x: Fraction, kind: str) -> Interval:
    if abs(x) > _MAX_ARG:
        raise UndecidedInitial(f"{kind} argument {x} exceeds the supported range |x| <= 64")
    ax = abs(x)
    growth = Fraction(3) ** (int(max(x, Fraction(0))) + 1) if kind == "exp" else Fraction(1)
    total, term, k = Fraction(0), Fraction(1), 0     # term = x**k / k!
    start = {"exp": 0, "sin": 1, "cos": 0}[kind]
    while True:
        if k >= start and (kind == "exp" or (k - start) % 2 == 0):
            sign = 1 if kind == "exp" else (-1) ** ((k - start) // 2)
            total += sign * term
        k += 1
        term = term * x / k
        tail = ax ** (k) / factorial(k) * growth        # |remainder| after terms < k
        if k > 2 * ax + 8 and tail < Fraction(1, 1 << 120):
            break
    return _down(total - tail), _up(total + tail)


def exp_interval(x: Fraction) -> Interval:
    """Exact rational lo <= exp(x) <= hi."""
    lo, hi = _series(Fraction(x), "exp")
    return max(lo, Fraction(0)), hi


def sin_interval(x: Fraction) -> Interval:
    lo, hi = _series(Fraction(x), "sin")
    return max(lo, Fraction(-1)), min(hi, Fraction(1))


def cos_interval(x: Fraction) -> Interval:
    lo, hi = _series(Fraction(x), "cos")
    return max(lo, Fraction(-1)), min(hi, Fraction(1))


def _imul(a: Interval, b: Interval) -> Interval:
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(ps), max(ps)


def _ieval(p: MPoly, env: Mapping[str, Interval]) -> Interval:
    lo = hi = Fraction(0)
    for e, c in p.terms.items():
        acc: Interval = (c, c)
        for name, k in zip(p.names, e, strict=True):
            for _ in range(k):
                acc = _imul(acc, env[name])
        lo, hi = lo + acc[0], hi + acc[1]
    if lo == hi:              # exact singleton: keep it exact (tiny values must not touch 0)
        return lo, hi
    return _down(lo), _up(hi)


def _iatom(kind: str, arg: Interval) -> Interval:
    lo, hi = arg
    if kind == "inv":
        if lo == hi == 0:
            raise UndefinedInitial("a denominator is exactly zero at t = 0")
        if lo <= 0 <= hi:
            raise UndecidedInitial("cannot decide whether a denominator vanishes at t = 0")
        if lo == hi:
            return 1 / lo, 1 / lo
        return _down(1 / hi), _up(1 / lo)
    if kind == "exp":
        return exp_interval(lo)[0], exp_interval(hi)[1]
    mid, rad = (lo + hi) / 2, (hi - lo) / 2           # |sin'|, |cos'| <= 1
    m = sin_interval(mid) if kind == "sin" else cos_interval(mid)
    return max(m[0] - rad, Fraction(-1)), min(m[1] + rad, Fraction(1))


# -- parsing to a tree ---------------------------------------------------------------------
def _parse(text: str, names: Sequence[str]) -> Node:
    check_expression_text(text, 20000)
    try:
        text = text.lstrip(" ")  # a leading space is not an indentation error
        tree = ast.parse(text, mode="eval")
    except (SyntaxError, RecursionError, MemoryError, ValueError) as e:
        raise ExpressionError(f"cannot parse expression: {e}") from None
    if sum(1 for _ in ast.walk(tree)) > MAX_NODES:
        raise ExpressionError(f"expression has more than {MAX_NODES} syntax nodes")
    allowed = set(names)

    def walk(n: ast.expr) -> Node:
        if isinstance(n, ast.Constant):
            if isinstance(n.value, bool) or not isinstance(n.value, (int, float)):
                raise ExpressionError("only numeric literals are allowed")
            src = ast.get_source_segment(text, n)
            try:
                return ("num", parse_rational((src or "").replace("_", "")))
            except ValueError:
                raise ExpressionError(f"unsupported literal {src!r}") from None
        if isinstance(n, ast.Name):
            if n.id not in allowed:
                raise ExpressionError(f"unknown name {n.id!r}")
            return ("var", n.id)
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.UAdd, ast.USub)):
            inner = walk(n.operand)
            return ("neg", inner) if isinstance(n.op, ast.USub) else inner
        if isinstance(n, ast.BinOp):
            if isinstance(n.op, ast.Pow):
                k = n.right
                if isinstance(k, ast.UnaryOp) and isinstance(k.op, ast.USub) and isinstance(
                        k.operand, ast.Constant) and type(k.operand.value) is int:
                    power = -k.operand.value
                elif isinstance(k, ast.Constant) and type(k.value) is int:
                    power = k.value
                else:
                    raise ExpressionError("exponents must be integer literals")
                if abs(power) > 64:
                    raise ExpressionError("exponents must lie in -64..64")
                return ("pow", walk(n.left), power)
            ops = {ast.Add: "add", ast.Sub: "sub", ast.Mult: "mul", ast.Div: "div"}
            for cls, name in ops.items():
                if isinstance(n.op, cls):
                    return (name, walk(n.left), walk(n.right))
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in _FUNCS
                and len(n.args) == 1 and not n.keywords):
            return (n.func.id, walk(n.args[0]))
        raise ExpressionError(f"unsupported syntax in {text!r}{syntax_hint(text)}")

    try:
        return walk(tree.body)
    except RecursionError:
        raise ExpressionError("expression nests too deeply") from None


# -- lifting -----------------------------------------------------------------------------------
@dataclass(frozen=True)
class Lifted:
    """A polynomial system equivalent to the elementary one (THEORY Theorem 12)."""

    aux: tuple[str, ...]                          # auxiliary state names, creation order
    rhs: tuple[MPoly, ...]                        # over ("t", *states, *aux, *params, *derived)
    atoms: tuple[tuple[str, str, MPoly], ...]     # (aux name, kind, argument MPoly)
    derived: tuple[tuple[str, MPoly], ...] = ()   # (name, D(params)): exact constants 1/D

    @property
    def is_polynomial(self) -> bool:
        return not self.aux


MAX_RATIONAL_TERMS = 20000


def rational_form(states: Sequence[str], params: Sequence[str], rhs: Sequence[str]
                  ) -> tuple[tuple[MPoly, MPoly], ...] | None:
    """Each right-hand side as an exact quotient N/D of polynomials in (t, states, params).

    Returns None when some right-hand side uses exp, sin or cos, or when the
    quotient grows past ``MAX_RATIONAL_TERMS`` terms. Used for direct rational
    tubes (THEORY Theorem 13); the quotient is not reduced, only kept exact.
    """
    names = ("t", *states, *params)
    one = MPoly.const(names, 1)

    def size(q: tuple[MPoly, MPoly]) -> int:
        return len(q[0].terms) + len(q[1].terms)

    def walk(n: Node) -> tuple[MPoly, MPoly]:
        kind = n[0]
        if kind == "num":
            return MPoly.const(names, n[1]), one
        if kind == "var":
            return MPoly.var(names, n[1]), one
        if kind == "neg":
            a, b = walk(n[1])
            return -a, b
        if kind in ("add", "sub", "mul", "div"):
            (a, b), (c, d) = walk(n[1]), walk(n[2])
            if kind == "mul":
                out = (a * c, b * d)
            elif kind == "div":
                if not c.terms:
                    raise ExpressionError("division by zero")
                # (a/b)/(c/d) = ad/(bc) only where d != 0 too; keep d in the
                # denominator so the tube's sign check on D also covers it.
                out = (a * d, b * c) if d == one else (a * d * d, b * c * d)
            elif b == d:
                out = (a + c if kind == "add" else a - c, b)
            else:
                out = (a * d + c * b if kind == "add" else a * d - c * b, b * d)
            if size(out) > MAX_RATIONAL_TERMS:
                raise OverflowError
            return out
        if kind == "pow":
            a, b = walk(n[1])
            k = n[2]
            if k < 0:
                if not a.terms:
                    raise ExpressionError("division by zero")
                # (a/b)^(-k) = b^k/a^k only where b != 0: keep b in D.
                out = (b ** -k, a ** -k) if b == one else (b ** (1 - k), a ** -k * b)
            elif k == 0 and b != one:
                # (a/b)^0 = 1 only where b != 0: keep b in D (as b/b).
                out = (b, b)
            else:
                out = (a ** k, b ** k)
            if size(out) > MAX_RATIONAL_TERMS:
                raise OverflowError
            return out
        raise LookupError(kind)                   # exp, sin, cos: not rational

    try:
        return tuple(walk(_parse(r, names)) for r in rhs)
    except (LookupError, OverflowError, ExpressionError):
        # Not usable in direct mode (e.g. an identically zero denominator): the
        # lifted path then decides, exactly as before Theorem 13 existed.
        return None


def lift_system(states: Sequence[str], params: Sequence[str], rhs: Sequence[str]) -> Lifted:
    """Parse elementary right-hand sides and polynomialize them exactly."""
    base = ("t", *states, *params)
    trees = [_parse(r, base) for r in rhs]
    atoms: dict[tuple[str, str], str] = {}        # (kind, canonical arg) -> aux name
    order: list[tuple[str, str, Node]] = []       # (aux, kind, arg tree)
    derived: dict[str, str] = {}                  # canonical arg -> derived parameter name
    derived_order: list[tuple[str, Node]] = []
    dynamic_names = {"t", *states}

    def dynamic(n: Node) -> bool:                  # depends on time or on some state
        if n[0] == "var":
            return n[1] in dynamic_names
        return any(dynamic(c) for c in n[1:] if isinstance(c, tuple))

    def has_var(n: Node) -> bool:
        return n[0] == "var" or n[0] in _FUNCS or any(
            has_var(c) for c in n[1:] if isinstance(c, tuple))

    def atom(kind: str, arg: Node) -> Node:
        if kind == "inv" and not dynamic(arg):    # 1/D(params): an exact constant per theta
            k = repr(arg)
            if k not in derived:
                derived[k] = f"__p{len(derived_order) + 1}"
                derived_order.append((derived[k], arg))
            return ("var", derived[k])
        key = (kind, repr(arg))
        if key not in atoms:
            if kind in ("sin", "cos"):            # sine and cosine always come as a pair
                for k in ("sin", "cos"):
                    kk = (k, repr(arg))
                    if kk not in atoms:
                        atoms[kk] = f"__{k}{len(order) + 1}"
                        order.append((atoms[kk], k, arg))
                        dynamic_names.add(atoms[kk])
            else:
                atoms[key] = f"__{kind}{len(order) + 1}"
                order.append((atoms[key], kind, arg))
                dynamic_names.add(atoms[key])
            if len(states) + len(order) > MAX_LIFTED_STATES:
                raise ExpressionError(f"lifting needs more than {MAX_LIFTED_STATES} states")
        return ("var", atoms[key])

    def norm(n: Node) -> Node:                     # replace atoms bottom-up
        op = n[0]
        if op in ("num", "var"):
            return n
        if op in _FUNCS:
            return atom(op, norm(n[1]))
        if op == "pow":
            inner = norm(n[1])
            if n[2] >= 0:
                return ("pow", inner, n[2])
            if not has_var(inner):
                return ("pow", ("div", ("num", Fraction(1)), inner), -n[2])
            return ("pow", atom("inv", inner), -n[2])
        if op == "div":
            num, den = norm(n[1]), norm(n[2])
            if not has_var(den):
                return ("div", num, den)
            return ("mul", num, atom("inv", den))
        if op == "neg":
            return ("neg", norm(n[1]))
        return (op, norm(n[1]), norm(n[2]))

    try:
        normalized = [norm(t) for t in trees]
    except RecursionError:
        raise ExpressionError("expression nests too deeply") from None
    aux = tuple(name for name, _, _ in order)
    dnames = tuple(name for name, _ in derived_order)
    names = ("t", *states, *aux, *params, *dnames)

    def to_poly(n: Node) -> MPoly:
        op = n[0]
        if op == "num":
            return MPoly.const(names, n[1])
        if op == "var":
            return MPoly.var(names, str(n[1]))
        if op == "neg":
            return -to_poly(n[1])
        if op == "pow":
            return to_poly(n[1]) ** int(n[2])
        if op == "div":                            # constant denominator only, by construction
            d = to_poly(n[2]).terms
            if any(any(e) for e in d) or not d.get((0,) * len(names)):
                raise ExpressionError("division by zero")
            return to_poly(n[1]).scale(1 / d[(0,) * len(names)])
        a, b = to_poly(n[1]), to_poly(n[2])
        return a + b if op == "add" else a - b if op == "sub" else a * b

    f = {s: to_poly(t) for s, t in zip(states, normalized, strict=True)}
    args = {name: to_poly(arg) for name, _, arg in order}
    kinds = {name: kind for name, kind, _ in order}

    def ddot(p: MPoly) -> MPoly:
        out = p.diff("t")
        for x in (*states, *aux):
            dp = p.diff(x)
            if dp.terms:
                out = out + dp * f[x]
        return out

    for name, kind, _ in order:                    # creation order: arguments use earlier atoms
        z = MPoly.var(names, name)
        g = ddot(args[name])
        if kind == "inv":
            f[name] = -(z * z * g)
        elif kind == "exp":
            f[name] = z * g
        elif kind == "sin":
            f[name] = MPoly.var(names, atoms[("cos", _key_of(order, name))]) * g
        else:
            f[name] = -(MPoly.var(names, atoms[("sin", _key_of(order, name))]) * g)
    return Lifted(aux, tuple(f[x] for x in (*states, *aux)),
                  tuple((name, kinds[name], args[name]) for name in aux),
                  tuple((name, to_poly(arg)) for name, arg in derived_order))


def _key_of(order: list[tuple[str, str, Node]], name: str) -> str:
    return next(repr(arg) for n, _, arg in order if n == name)


def initial_enclosure(lifted: Lifted, names: Sequence[str], u0: Mapping[str, Fraction],
                      params: Mapping[str, Fraction]) -> dict[str, Interval]:
    """Exact rational intervals containing every auxiliary state's initial value."""
    env: dict[str, Interval] = {"t": (Fraction(0), Fraction(0))}
    env.update({k: (v, v) for k, v in u0.items()})
    env.update({k: (v, v) for k, v in params.items()})
    out: dict[str, Interval] = {}
    for name, value in derived_values(lifted, params).items():
        env[name] = (value, value)
    for name, kind, arg in lifted.atoms:            # arguments only use earlier atoms
        out[name] = env[name] = _iatom(kind, _ieval(arg, env))
    return out


def derived_values(lifted: Lifted, params: Mapping[str, Fraction]) -> dict[str, Fraction]:
    """Exact values 1/D(theta) of the derived parameters (in creation order)."""
    env = dict(params)
    out: dict[str, Fraction] = {}
    for name, arg in lifted.derived:
        d = arg({k: env.get(k, Fraction(0)) for k in arg.names})
        if d == 0:
            raise ExpressionError("a parameter-only denominator vanishes at this theta")
        out[name] = env[name] = 1 / d
    return out


def derived_enclosure_box(lifted: Lifted, params: Mapping[str, Interval]
                          ) -> dict[str, Interval]:
    """Enclose constant reciprocals uniformly; correlations may only widen bounds."""
    env = dict(params)
    out: dict[str, Interval] = {}
    for name, arg in lifted.derived:
        out[name] = env[name] = _iatom("inv", _ieval(arg, env))
    return out


def initial_enclosure_box(lifted: Lifted, u0: Mapping[str, Interval],
                          params: Mapping[str, Interval]) -> dict[str, Interval]:
    """Uniform auxiliary initial enclosures over a closed parameter box."""
    env: dict[str, Interval] = {"t": (Fraction(0), Fraction(0)), **u0, **params}
    env.update(derived_enclosure_box(lifted, params))
    out: dict[str, Interval] = {}
    for name, kind, arg in lifted.atoms:
        out[name] = env[name] = _iatom(kind, _ieval(arg, env))
    return out
