"""Stored error envelopes: the exact comparison test of THEORY Theorem 14.

A tube around a candidate p is given by one polynomial e_m(t) per state. This module decides,
in exact rational arithmetic, whether e is a strict upper solution of the comparison system of
the error u - p, for a fixed parameter or uniformly over a parameter box.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from fractions import Fraction

from .mpoly import MPoly
from .poly import Poly, bernstein_coeffs

__all__ = ["ExpansionLimit", "Form", "compose", "form_mul", "negative", "upper_solution",
           "point_envelope"]


class ExpansionLimit(ValueError):
    pass


Form = dict[tuple[int, ...], Poly]


def form_mul(a: Form, b: Form) -> Form:
    if len(a) * len(b) > 20000:
        raise ExpansionLimit('uniform expansion exceeds 20000 terms')
    out: Form = {}
    for ea, pa in a.items():
        for eb, pb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb, strict=True))
            out[e] = out.get(e, Poly()) + pa * pb
    return out


def compose(f: MPoly, forms: Sequence[Form], size: int) -> Form:
    """f with variable v replaced by forms[v], a polynomial in ``size`` deviations."""
    out: Form = {}
    powers: list[list[Form]] = [[{(0,) * size: Poly.const(1)}] for _ in forms]
    for ex, c in f.terms.items():
        term: Form = {(0,) * size: Poly.const(c)}
        for cache, form, k in zip(powers, forms, ex, strict=True):
            while len(cache) <= k:
                cache.append(form_mul(cache[-1], form))
            if k:
                term = form_mul(term, cache[k])
        for e, q in term.items():
            out[e] = out.get(e, Poly()) + q
        if len(out) > 20000:
            raise ExpansionLimit('uniform expansion exceeds 20000 terms')
    return out


def negative(signed: Sequence[Poly], absolute: Sequence[Poly], depth: int) -> bool:
    """Prove sum(signed) + sum |absolute| < 0 on [0, 1]: False means not proved.

    On [0, 1] a polynomial with Bernstein coefficients b_i satisfies |q| <= sum |b_i| B_i, so
    it is enough that the coefficients of the sum of these majorants are negative. Otherwise
    the interval is halved, ``depth`` times at most.
    """
    top = Poly()
    for p in signed:
        top = top + p
    degree = max([top.degree(), 0, *(p.degree() for p in absolute)])
    total = bernstein_coeffs(top, degree)
    for p in absolute:
        total = [a + abs(b) for a, b in zip(total, bernstein_coeffs(p, degree), strict=True)]
    if max(total) < 0:
        return True
    # The first and last coefficients are values of the bounded function.
    if depth == 0 or total[0] >= 0 or total[-1] >= 0:
        return False
    half = Fraction(1, 2)
    return all(negative([_restrict(p, a, half) for p in signed],
                         [_restrict(p, a, half) for p in absolute], depth - 1)
               for a in (Fraction(0), half))


def upper_solution(num: MPoly, den: MPoly | None, i: int, states: Sequence[str],
                    speed: Form, bars: Sequence[Poly], slope: Poly,
                    expand: Callable[[MPoly, bool], Form], zero: tuple[int, ...],
                    depth: int, part: Callable[[tuple[int, ...]], bool] | None = None) -> bool:
    """Prove D e_i' > dH/dx_i e_i + sum_j |dH/dx_j| e_j + |H(p)| on the tube, for the rate N/D
    of state i and H = N - p_i' D, with D > 0 there; D is 1 if ``den`` is None.
    With ``part``, only the monomials of H(p) that it selects are counted.
    """
    def tilted(f: MPoly, g: MPoly | None, tube: bool) -> Form:
        """f - p_i' g over the leaf."""
        out = expand(f, tube)
        for e, q in (speed if g is None else form_mul(speed, expand(g, tube))).items():
            out[e] = out.get(e, Poly()) - q
        return out

    signed, absolute = [-slope], []
    sign = 1
    if den is not None:
        size = expand(den, True)
        middle = size.pop(zero, Poly())
        sign = 1 if middle(0) > 0 else -1
        if not negative([middle.scale(-sign)], list(size.values()), depth):
            return False
        signed = [middle.scale(-sign) * slope]
        absolute = [q * slope for q in size.values()]
    absolute += [q for a, q in tilted(num, den, False).items() if part is None or part(a)]
    for j, state in enumerate(states):
        if den is None:
            row = expand(num.diff(state), True)
        else:
            row = tilted(num.diff(state), den.diff(state), True)
        if i == j:
            signed.append(row.pop(zero, Poly()).scale(sign) * bars[j])
        absolute += [q * bars[j] for q in row.values()]
    return negative(signed, absolute, depth)


def _restrict(p: Poly, start: Fraction, width: Fraction) -> Poly:
    """p(start + width x)."""
    out = Poly()
    for c in reversed(p.coeffs):
        out = out * Poly([start, width]) + c
    return out


def point_envelope(rates: Sequence[tuple[MPoly, MPoly | None]], states: Sequence[str],
                   breaks: Sequence[Fraction], pieces: Sequence[Sequence[Poly]],
                   envelope: Sequence[Sequence[Poly]],
                   start: Sequence[tuple[Fraction, Fraction]], depth: int) -> str | None:
    """Prove |u_m - p_m| <= e_m on every segment, for one parameter; None, or what failed.

    ``rates`` are the exact right-hand sides N/D over (t, states), with D = None for 1, and
    ``start`` holds an interval containing the initial value of every state.
    """
    n = len(states)
    zero = (0,) * n
    for k, ps in enumerate(pieces):
        for i, p in enumerate(ps):
            if k:
                entry = envelope[k-1][i](1) + abs(p(0) - pieces[k-1][i](1))
            else:
                entry = max(abs(p(0) - v) for v in start[i])
            if envelope[k][i](0) < entry:
                return f"segment {k}: the envelope misses the entry error"
        h = breaks[k+1] - breaks[k]

        def expand(f: MPoly, tube: bool, k: int = k, h: Fraction = h) -> Form:
            forms: list[Form] = [{zero: Poly([breaks[k], h])}]
            for i, p in enumerate(pieces[k]):
                form = {zero: p}
                if tube:
                    form[tuple(int(j == i) for j in range(n))] = envelope[k][i]
                forms.append(form)
            return compose(f, forms, n)
        for i, (num, den) in enumerate(rates):
            if not upper_solution(num, den, i, states, {zero: ps[i].deriv().scale(1/h)},
                                  envelope[k], envelope[k][i].deriv().scale(1/h), expand,
                                  zero, depth):
                return f"segment {k}: the envelope is not an upper solution"
    return None
