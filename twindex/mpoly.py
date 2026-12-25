"""Exact multivariate polynomials and a safe expression parser (trusted core).

A polynomial is a mapping from exponent tuples to nonzero Fractions over a fixed,
ordered list of variable names. ``parse_expression`` accepts a tiny, closed
grammar built from Python syntax: numbers, names, ``+ - *``, ``/`` by a nonzero
constant and ``**`` with a literal nonnegative integer exponent. Decimal literals
are read exactly from their source text ("0.1" is 1/10, never a binary float),
so a model written as a string has an exact meaning.
"""

from __future__ import annotations

import ast
import keyword
import re
from collections.abc import Mapping, Sequence
from fractions import Fraction
from typing import Any, TypeGuard

from .poly import Poly
from .rational import parse_rational

__all__ = ["MPoly", "ExpressionError", "parse_expression", "evaluate_rational"]

Exps = tuple[int, ...]
_MAX_DEGREE = 64
_MAX_POWER_BITS = 1 << 16   # cap on the coefficient size a power may produce
_MAX_TERMS = 20000


def _exact(c: object) -> Fraction:
    """Exact coefficient: int or Fraction only (never float or bool)."""
    if isinstance(c, bool) or not isinstance(c, (int, Fraction)):
        raise ValueError(f"coefficient {c!r} must be an int or Fraction")
    return Fraction(c)


class ExpressionError(ValueError):
    """The expression is outside the accepted polynomial grammar."""


class MPoly:
    """Immutable polynomial over named variables with exact rational coefficients."""

    __slots__ = ("_names", "_terms")
    _names: tuple[str, ...]
    _terms: tuple[tuple[Exps, Fraction], ...]

    def __init__(self, names: Sequence[str], terms: Mapping[Exps, Fraction] | None = None):
        names = tuple(names)
        if any(not is_plain_identifier(n) for n in names) or len(
            set(names)
        ) != len(names):
            raise ValueError("variable names must be distinct identifiers")
        clean: dict[Exps, Fraction] = {}
        for e, c in (terms or {}).items():
            e = tuple(e)
            if len(e) != len(names) or any(
                type(k) is not int or k < 0 or k > _MAX_DEGREE for k in e
            ):
                raise ValueError(f"exponents must be ints in 0..{_MAX_DEGREE}, one per variable")
            if sum(e) > _MAX_DEGREE:
                raise ValueError(f"total degree must be at most {_MAX_DEGREE}")
            c = _exact(c)
            if c:
                clean[e] = clean.get(e, Fraction(0)) + c
        if len(clean) > _MAX_TERMS:
            raise ValueError(f"polynomial has more than {_MAX_TERMS} terms")
        object.__setattr__(self, "_names", names)
        object.__setattr__(self, "_terms", tuple(sorted((e, c) for e, c in clean.items() if c)))

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("MPoly is immutable")

    def __reduce__(self) -> tuple[type[MPoly], tuple[Any, ...]]:
        """Copies sent to another process go through the validating constructor."""
        return MPoly, (self._names, self.terms)

    @property
    def names(self) -> tuple[str, ...]:
        return self._names

    @property
    def terms(self) -> dict[Exps, Fraction]:
        return dict(self._terms)

    @staticmethod
    def const(names: Sequence[str], c: Fraction | int) -> MPoly:
        return MPoly(names, {(0,) * len(names): _exact(c)})

    @staticmethod
    def var(names: Sequence[str], name: str) -> MPoly:
        e = [0] * len(names)
        e[list(names).index(name)] = 1
        return MPoly(names, {tuple(e): Fraction(1)})

    def _check(self, o: MPoly) -> None:
        if o._names != self._names:
            raise ValueError("variable lists differ")

    def __add__(self, o: MPoly) -> MPoly:
        self._check(o)
        t = self.terms
        for e, c in o._terms:
            t[e] = t.get(e, Fraction(0)) + c
        return MPoly(self._names, t)

    def __neg__(self) -> MPoly:
        return MPoly(self._names, {e: -c for e, c in self._terms})

    def __sub__(self, o: MPoly) -> MPoly:
        return self + (-o)

    def __mul__(self, o: MPoly) -> MPoly:
        self._check(o)
        if len(self._terms) * len(o._terms) > 50 * _MAX_TERMS:
            raise ValueError("product too large")
        t: dict[Exps, Fraction] = {}
        for e1, c1 in self._terms:
            for e2, c2 in o._terms:
                e = tuple(a + b for a, b in zip(e1, e2, strict=True))
                t[e] = t.get(e, Fraction(0)) + c1 * c2
        return MPoly(self._names, t)

    def __pow__(self, k: int) -> MPoly:
        if isinstance(k, bool) or not isinstance(k, int) or k < 0:
            raise ValueError("exponent must be a nonnegative int")
        if self.degree() * k > _MAX_DEGREE:
            raise ValueError(f"total degree would exceed {_MAX_DEGREE}")
        bits = max((c.numerator.bit_length() + c.denominator.bit_length()
                    for _, c in self._terms), default=0)
        if bits * k > _MAX_POWER_BITS:
            raise ValueError("a power would produce coefficients that are too large")
        out = MPoly.const(self._names, 1)
        for _ in range(k):
            out = out * self
        return out

    def scale(self, c: Fraction) -> MPoly:
        cv = _exact(c)
        return MPoly(self._names, {e: cv * v for e, v in self._terms})

    def degree(self) -> int:
        return max((sum(e) for e, _ in self._terms), default=-1)

    def diff(self, name: str) -> MPoly:
        i = self._names.index(name)
        t: dict[Exps, Fraction] = {}
        for e, c in self._terms:
            if e[i]:
                ne = list(e)
                ne[i] -= 1
                t[tuple(ne)] = t.get(tuple(ne), Fraction(0)) + c * e[i]
        return MPoly(self._names, t)

    def substitute(self, values: Mapping[str, Fraction], keep: Sequence[str]) -> MPoly:
        """Fix the variables in ``values`` exactly; the result lives over ``keep``."""
        if set(values) | set(keep) != set(self._names) or set(values) & set(keep):
            raise ValueError("substitute must split the variables into fixed and kept")
        vals = {n: _exact(v) for n, v in values.items()}
        idx = [self._names.index(n) for n in keep]
        t: dict[Exps, Fraction] = {}
        for e, c in self._terms:
            v = c
            for n, val in vals.items():
                v *= val ** e[self._names.index(n)]
            if v:
                ne = tuple(e[i] for i in idx)
                t[ne] = t.get(ne, Fraction(0)) + v
        return MPoly(tuple(keep), t)

    def compose(self, polys: Sequence[Poly]) -> Poly:
        """Substitute one univariate polynomial for each variable (in order)."""
        if len(polys) != len(self._names):
            raise ValueError("need one polynomial per variable")
        powers: list[list[Poly]] = [[Poly.const(1)] for _ in polys]
        out = Poly()
        for e, c in self._terms:
            term = Poly.const(c)
            for i, k in enumerate(e):
                while len(powers[i]) <= k:
                    powers[i].append(powers[i][-1] * polys[i])
                if k:
                    term = term * powers[i][k]
            out = out + term
        return out

    def __call__(self, values: Mapping[str, Fraction]) -> Fraction:
        acc = Fraction(0)
        for e, c in self._terms:
            v = c
            for n, k in zip(self._names, e, strict=True):
                if k:
                    v *= _exact(values[n]) ** k
            acc += v
        return acc

    def __eq__(self, other: object) -> bool:
        if isinstance(other, MPoly):
            return self._names == other._names and self._terms == other._terms
        return NotImplemented

    def __hash__(self) -> int:
        return hash((self._names, self._terms))

    def __repr__(self) -> str:
        return f"MPoly({self.to_string()!r})"

    def to_string(self) -> str:
        if not self._terms:
            return "0"
        parts = []
        for e, c in self._terms:
            mono = "*".join(n if k == 1 else f"{n}**{k}"
                            for n, k in zip(self._names, e, strict=True) if k)
            coef = f"({c})" if c.denominator != 1 or c < 0 else str(c)
            parts.append(coef if not mono else (mono if c == 1 else f"{coef}*{mono}"))
        return " + ".join(parts)


_MAX_POWER = _MAX_DEGREE

# Expressions are read with Python's ``ast``, which silently NFKC-normalises
# identifiers (a math-italic k is read as k) and drops ``#`` comments. Both would
# let the text a person reads differ from what is checked, so the trusted grammar
# is restricted to plain ASCII: names, decimal literals, + - * / ** ( ) . and spaces.
_EXPR_TEXT = re.compile(r"[A-Za-z0-9_+\-*/(). ]*")
_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def is_plain_identifier(name: object) -> TypeGuard[str]:
    """An ASCII identifier ``[A-Za-z_][A-Za-z0-9_]*`` (the only names the checker accepts)."""
    return (isinstance(name, str) and _IDENT.fullmatch(name) is not None
            and not keyword.iskeyword(name))


def check_expression_text(text: object, limit: int, what: str = "expression") -> str:
    """Reject anything outside the plain-ASCII expression grammar before parsing."""
    if not isinstance(text, str) or len(text) > limit:
        raise ExpressionError(f"{what} must be a string of at most {limit} characters")
    if _EXPR_TEXT.fullmatch(text) is None:
        bad = next(c for c in text if _EXPR_TEXT.fullmatch(c) is None)
        raise ExpressionError(f"{what} may use only ASCII letters, digits, _, + - * / ** "
                              f"( ) . and spaces; found {bad!r}{syntax_hint(text)}")
    return text


def parse_expression(text: str, names: Sequence[str]) -> MPoly:
    """Parse a polynomial expression over ``names`` exactly (see module docstring)."""
    check_expression_text(text, 20000)
    try:
        text = text.lstrip(" ")  # a leading space is not an indentation error
        tree = ast.parse(text, mode="eval")
    except SyntaxError as e:
        raise ExpressionError(f"cannot parse {text[:80]!r}: {e.msg}") from None
    except (RecursionError, MemoryError, ValueError) as e:
        raise ExpressionError(f"cannot parse expression: {e}") from None
    if sum(1 for _ in ast.walk(tree)) > 5000:
        raise ExpressionError("expression has more than 5000 syntax nodes")
    names = tuple(names)

    def const_value(node: ast.expr) -> Fraction | None:
        try:
            p = walk(node)
        except ExpressionError:
            return None
        terms = p.terms
        if all(not any(e) for e in terms):
            return terms.get((0,) * len(names), Fraction(0))
        return None

    def walk(node: ast.expr) -> MPoly:
        if isinstance(node, ast.Constant):
            v = node.value
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ExpressionError("only numeric literals are allowed")
            src = ast.get_source_segment(text, node)
            if src is None:
                raise ExpressionError("cannot read a numeric literal")
            try:
                return MPoly.const(names, parse_rational(src.replace("_", "")))
            except ValueError:
                raise ExpressionError(f"unsupported literal {src!r}") from None
        if isinstance(node, ast.Name):
            if node.id not in names:
                raise ExpressionError(f"unknown name {node.id!r}; allowed: {', '.join(names)}")
            return MPoly.var(names, node.id)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            inner = walk(node.operand)
            return -inner if isinstance(node.op, ast.USub) else inner
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Pow):
                k = node.right
                if not (isinstance(k, ast.Constant) and type(k.value) is int
                        and 0 <= k.value <= _MAX_POWER):
                    raise ExpressionError(f"exponents must be integer literals 0..{_MAX_POWER}")
                return walk(node.left) ** k.value
            a, b = walk(node.left), node.right
            if isinstance(node.op, ast.Add):
                return a + walk(b)
            if isinstance(node.op, ast.Sub):
                return a - walk(b)
            if isinstance(node.op, ast.Mult):
                return a * walk(b)
            if isinstance(node.op, ast.Div):
                d = const_value(b)
                if d is None or d == 0:
                    raise ExpressionError("division is only allowed by a nonzero constant")
                return a.scale(1 / d)
        raise ExpressionError(f"unsupported syntax in {text!r}")

    try:
        return walk(tree.body)
    except RecursionError:
        raise ExpressionError("expression nests too deeply") from None
    except ValueError as e:
        if isinstance(e, ExpressionError):
            raise
        raise ExpressionError(f"{text!r}: {e}") from None


#: Largest numerator/denominator size (bits) allowed anywhere while evaluating a
#: derived target; checked before every power and after every operation.
MAX_TARGET_BITS = 16384


def _bits(q: Fraction) -> int:
    return max(q.numerator.bit_length(), q.denominator.bit_length())


def evaluate_rational(text: str, values: Mapping[str, Fraction]) -> Fraction:
    """Exactly evaluate a rational expression (+ - * /, integer powers) at given values.

    Used for derived targets such as R0 = beta/gamma. Names must be keys of
    ``values``; division by zero, functions and non-integer powers are errors.
    """
    check_expression_text(text, 2000, "target expression")
    try:
        text = text.lstrip(" ")  # a leading space is not an indentation error
        tree = ast.parse(text, mode="eval")
    except (SyntaxError, RecursionError, MemoryError, ValueError) as e:
        raise ExpressionError(f"cannot parse target expression: {e}") from None
    if sum(1 for _ in ast.walk(tree)) > 500:
        raise ExpressionError("target expression has more than 500 syntax nodes")

    def walk(n: ast.expr) -> Fraction:
        if isinstance(n, ast.Constant):
            if isinstance(n.value, bool) or not isinstance(n.value, (int, float)):
                raise ExpressionError("only numeric literals are allowed")
            src = (ast.get_source_segment(text, n) or "").replace("_", "")
            try:
                return parse_rational(src)    # same literal limits as certificates
            except ValueError:
                raise ExpressionError(f"unsupported literal {src[:40]!r}") from None
        if isinstance(n, ast.Name):
            if n.id not in values:
                raise ExpressionError(f"unknown name {n.id!r} in target expression")
            return checked(_exact(values[n.id]))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.UAdd, ast.USub)):
            v = walk(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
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
                base = walk(n.left)
                if base == 0 and power < 0:
                    raise ExpressionError("division by zero in target expression")
                if _bits(base) * abs(power) > MAX_TARGET_BITS:   # before computing it
                    raise ExpressionError("target expression value too large")
                return checked(base ** power)
            a, b = walk(n.left), walk(n.right)
            if _bits(a) + _bits(b) > 2 * MAX_TARGET_BITS:
                raise ExpressionError("target expression value too large")
            if isinstance(n.op, ast.Add):
                return checked(a + b)
            if isinstance(n.op, ast.Sub):
                return checked(a - b)
            if isinstance(n.op, ast.Mult):
                return checked(a * b)
            if isinstance(n.op, ast.Div):
                if b == 0:
                    raise ExpressionError("division by zero in target expression")
                return checked(a / b)
        raise ExpressionError(f"unsupported syntax in target expression {text[:80]!r}")

    def checked(q: Fraction) -> Fraction:
        if _bits(q) > MAX_TARGET_BITS:
            raise ExpressionError("target expression value too large")
        return q

    try:
        return walk(tree.body)
    except RecursionError:
        raise ExpressionError("target expression nests too deeply") from None


def syntax_hint(text: str) -> str:
    """A short suggestion for common expression mistakes ('' if none applies)."""
    import re
    if "^" in text:
        return "; use ** for powers, e.g. x**2"
    unknown = sorted({f for f in re.findall(r"([A-Za-z_]\w*)\s*\(", text)
                      if f not in ("exp", "sin", "cos")})
    if unknown:
        return (f"; function {unknown[0]!r} is not supported (supported: exp, sin, cos, "
                "+ - * /, and ** with integer exponents)")
    return ""
