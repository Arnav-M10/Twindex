"""Independent exact checks for the incoming elementary lifting (31de017).

Skipped on the polynomial-only branch; active once Claude's lifting is merged.
No scipy or float references are needed for these trusted-core checks.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F

import pytest

elementary = pytest.importorskip("twindex.elementary")

from twindex.mpoly import MPoly  # noqa: E402
from twindex.ode import ODEModel  # noqa: E402


@pytest.mark.parametrize("x", [F(-64), F(-7, 3), F(0), F(1, 3), F(63, 2), F(64)])
def test_exp_against_high_precision_decimal(x):
    with localcontext() as ctx:
        ctx.prec = 140
        ref = F((Decimal(x.numerator) / Decimal(x.denominator)).exp())
    lo, hi = elementary.exp_interval(x)
    # Decimal error at this precision is far below this allowance, even at exp(64).
    allowance = F(1, 10**100) if x else F(0)
    assert lo <= ref - allowance <= ref + allowance <= hi


def trig_reference(x, cosine):
    """Independent alternating-series enclosure once terms are decreasing."""
    k = 0 if cosine else 1
    term = F(1) if cosine else x
    total = term
    while True:
        term *= -x*x / ((k+1)*(k+2))
        k += 2
        if k > abs(x) + 2 and abs(term) < F(1, 2**220):
            return min(total, total+term), max(total, total+term)
        total += term


@pytest.mark.parametrize("x", [F(-64), F(-7, 3), F(0), F(1, 3), F(63, 2), F(64)])
def test_trig_against_independent_exact_series(x):
    for cosine, fn in [(False, elementary.sin_interval), (True, elementary.cos_interval)]:
        lo, hi = fn(x)
        a, b = trig_reference(x, cosine)
        assert lo <= a <= b <= hi


@pytest.mark.parametrize("rhs", [
    ["exp(sin(x))+1/(2+cos(y))", "sin(x)+exp(y)"],
    ["1/(2+exp(x))", "cos(sin(t+x))"],
    ["exp(y)", "sin(x)"],
])
def test_nested_and_cross_coupled_chain_rules(rhs):
    m = ODEModel(["x", "y"], ["a"], rhs, ["0", "1"])
    assert m.lifted is not None
    f = dict(zip(m.states, m.rhs, strict=True))
    names = m.rhs[0].names

    def ddot(p):
        out = p.diff("t")
        for state in m.states:
            out = out + p.diff(state)*f[state]
        return out

    one = MPoly.const(names, 1)
    for name, kind, arg in m.lifted.atoms:
        z = MPoly.var(names, name)
        if kind == "inv":
            assert ddot(arg*z) == ddot(arg)*z*(one-arg*z)
        elif kind == "exp":
            assert f[name] == z*ddot(arg)
        elif kind == "sin":
            cname = next(n for n, k, g in m.lifted.atoms if k == "cos" and g == arg)
            c = MPoly.var(names, cname)
            assert f[name] == c*ddot(arg)
            assert f[cname] == -z*ddot(arg)
            assert ddot(z*z+c*c) == MPoly.const(names, 0)


def test_dedupe_and_nested_derived_parameters():
    m = ODEModel(["x"], ["a"], ["exp(x)+exp((x))+sin(x)+cos(x)"], ["0"])
    assert len(m.states) == 4
    m = ODEModel(["x"], ["a", "b"], ["2/(1/a+1/b)"], ["0"])
    rhs, _ = m.specialise([F(2), F(3)])
    assert rhs[0]({"t": F(0), "x": F(0)}) == F(12, 5)
