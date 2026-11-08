"""Affine candidate families over a parameter box (trusted core; exact arithmetic only).

On a box B = c +- h a certificate may use, instead of one candidate p, the family

    p_D(x) = p0(x) + sum_j D_j s_j(x),    D in prod_j [-h_j, h_j],   theta = c + D,

with every s_j vanishing at 0 and 1. Expanding the residual exactly,

    r(x; D) = -p_D'' + q(x; c + D) f(p_D) - g = sum_alpha D^alpha R_alpha(x),

gives the uniform bound sup_{x, D} |r| <= sum_alpha h^alpha sup_x |R_alpha|
(docs/THEORY.md, Theorem 3'). The polynomial p_D(x_i) at a sensor is affine in D,
so its exact range over the box is a_i +- sum_j h_j |s_j(x_i)|.
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction

from .model import Model
from .poly import Poly, sup_abs_bound

__all__ = ["MAX_EXPANSION_TERMS", "ExpansionTooLarge", "affine_residual_bound", "sensor_range"]

#: Largest number of D-monomials an exact residual expansion may have.
MAX_EXPANSION_TERMS = 20_000

Exponent = tuple[int, ...]
MPoly = dict[Exponent, Poly]  # sum over exponents alpha of D^alpha * coefficient(x)


class ExpansionTooLarge(ValueError):
    """The exact expansion would exceed MAX_EXPANSION_TERMS monomials."""


def _add_into(acc: MPoly, other: MPoly) -> None:
    for k, v in other.items():
        s = acc[k] + v if k in acc else v
        if s.coeffs:
            acc[k] = s
        elif k in acc:
            del acc[k]


def _mul(a: MPoly, b: MPoly) -> MPoly:
    out: MPoly = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(i + j for i, j in zip(ka, kb, strict=True))
            prod = va * vb
            s = out[k] + prod if k in out else prod
            if s.coeffs:
                out[k] = s
            elif k in out:
                del out[k]
            if len(out) > MAX_EXPANSION_TERMS:
                raise ExpansionTooLarge(f"expansion exceeds {MAX_EXPANSION_TERMS} terms")
    return out


def _pow(a: MPoly, m: int, n: int) -> MPoly:
    result: MPoly = {(0,) * n: Poly([1])}
    base = a
    while m:
        if m & 1:
            result = _mul(result, base)
        m >>= 1
        if m:
            base = _mul(base, base)
    return result


def _unit(n: int, j: int) -> Exponent:
    return tuple(1 if i == j else 0 for i in range(n))


def residual_expansion(model: Model, center: Sequence[Fraction], p0: Poly,
                       sens: Sequence[Poly],
                       directions: Sequence[Poly] | None = None) -> MPoly:
    """Exact coefficients R_alpha(x) of r(x; D) = sum_alpha D^alpha R_alpha(x).

    By default theta = center + D, so q(theta) = q(center) + sum_j D_j B_j. With
    ``directions`` (polynomials E_k) the family is oriented: theta = center + A D
    and q(theta) = q(center) + sum_k D_k E_k with E_k = sum_j A_jk B_j.
    """
    n = model.num_params
    basis = model.basis if directions is None else tuple(directions)
    if len(basis) != n:
        raise ValueError(f"need {n} directions")
    zero: Exponent = (0,) * n
    p_family: MPoly = {zero: p0}
    for j, s in enumerate(sens):
        if s.coeffs:
            p_family[_unit(n, j)] = s
    f_family: MPoly = {}
    for m, a in model.nonlinearity:
        term = _pow(p_family, m, n)
        _add_into(f_family, {k: v.scale(a) for k, v in term.items()})
    q_family: MPoly = {zero: model.q(center)}
    for j, bj in enumerate(basis):
        if bj.coeffs:
            q_family[_unit(n, j)] = bj
    out = _mul(q_family, f_family) if f_family else {}
    lin: MPoly = {k: -v.deriv(2) for k, v in p_family.items()}
    lin[zero] = lin.get(zero, Poly()) - model.source
    _add_into(out, {k: v for k, v in lin.items() if v.coeffs})
    return out


def affine_residual_bound(
    model: Model,
    center: Sequence[Fraction],
    half_width: Sequence[Fraction],
    p0: Poly,
    sens: Sequence[Poly],
    depth: int,
    high_order_depth: int = 2,
    directions: Sequence[Poly] | None = None,
) -> Fraction:
    """Certified bound of sup over x in [0,1] and D in the box of |r(x; D)|.

    Terms of total degree <= 1 in D use ``depth`` subdivision levels, higher-order
    terms use ``min(depth, high_order_depth)``; every choice is sound.
    """
    expansion = residual_expansion(model, center, p0, sens, directions)
    rho = Fraction(0)
    for alpha, coeff in expansion.items():
        weight = Fraction(1)
        for hj, aj in zip(half_width, alpha, strict=True):
            if aj:
                weight *= hj**aj
        if weight == 0:
            continue
        d = depth if sum(alpha) <= 1 else min(depth, high_order_depth)
        rho += weight * sup_abs_bound(coeff, d)
    return rho


def sensor_range(
    p0: Poly, sens: Sequence[Poly], half_width: Sequence[Fraction], x: Fraction
) -> tuple[Fraction, Fraction]:
    """Exact range [lo, hi] of p_D(x) = p0(x) + sum_j D_j s_j(x) over |D_j| <= h_j."""
    a = p0(x)
    spread = sum((h * abs(s(x)) for h, s in zip(half_width, sens, strict=True)), Fraction(0))
    return a - spread, a + spread
