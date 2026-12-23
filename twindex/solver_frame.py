"""Untrusted generator of frame witnesses (THEORY Theorem 16) for polynomial ODE models.

Integrates the state and the frame ``W' = -W dF/du(t, p) - diag(decay) W`` by truncated Taylor
series in exact fixed-point arithmetic, one polynomial piece per step. Nothing here is trusted:
``check_witness_ode`` decides whether the result proves anything.
"""
from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction

from .checker import Report, Verdict
from .model import ProblemError
from .ode import ODECandidate, ODEProblem, check_witness_ode
from .poly import Poly
from .rational import parse_rational

__all__ = ["frame_candidate", "fit_frame_witness"]


def _round(q: Fraction, scale: int) -> Fraction:
    return Fraction((2 * q.numerator * scale + q.denominator) // (2 * q.denominator), scale)


def frame_candidate(problem: ODEProblem, theta: Sequence[Fraction | int | str], *,
                    per_unit: int = 8, degree: int = 10, digits: int = 14,
                    radius: Sequence[Fraction | int | str] | None = None,
                    decay: Sequence[Fraction | int | str] | None = None,
                    frame_start: Sequence[Sequence[Fraction | int | str]] | None = None,
                    horizon: Fraction | int | str | None = None) -> ODECandidate:
    """Candidate with a frame on steps of length 1/per_unit, coefficients on a 10**-digits grid.

    ``radius`` defaults to 10**-(digits // 2) times the size of each initial value (at least 1).
    """
    m = problem.model
    if m.lifted is not None:
        raise ProblemError("frame_candidate needs polynomial right-hand sides")
    th = [parse_rational(v) for v in theta]
    f, u0 = m.specialise(th)
    n = len(m.states)
    end = problem.horizon if horizon is None else parse_rational(horizon)
    steps = max(1, -((-end.numerator * per_unit) // end.denominator))
    h = Fraction(1, per_unit)
    scale = 10 ** digits
    jac = [[f[i].diff(s) for s in m.states] for i in range(n)]
    lam = [Fraction(0)] * n if decay is None else [parse_rational(v) for v in decay]
    state = [_round(v, scale) if v.denominator != 1 and scale % v.denominator else v for v in u0]
    if frame_start is None:
        w0 = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    else:
        w0 = [[parse_rational(v) for v in row] for row in frame_start]
    pieces, frames = [], []
    for k in range(steps):
        tp = Poly([k * h, h])
        cs = [[v] for v in state]
        for i in range(degree):
            ps = [Poly(c) for c in cs]
            for j in range(n):
                rate = f[j].compose([tp, *ps]).coeffs
                cs[j].append(_round(h * (rate[i] if i < len(rate) else 0) / (i + 1), scale))
        ps = [Poly(c) for c in cs]
        a = [[jac[i][j].compose([tp, *ps]).coeffs for j in range(n)] for i in range(n)]
        ws = [[[w0[j][c]] for c in range(n)] for j in range(n)]
        for i in range(degree):
            for j in range(n):
                new = []
                for c in range(n):
                    acc = lam[j] * ws[j][c][i]
                    for q in range(n):
                        col = a[q][c]
                        acc += sum((ws[j][q][i - d] * col[d]
                                    for d in range(min(i, len(col) - 1) + 1)), Fraction(0))
                    new.append(_round(-h * acc / (i + 1), scale))
                for c in range(n):
                    ws[j][c].append(new[c])
        pieces.append(tuple(ps))
        frames.append(tuple(tuple(Poly(c) for c in row) for row in ws))
        state = [sum(c, Fraction(0)) for c in cs]
        w0 = [[sum(c, Fraction(0)) for c in row] for row in ws]
    if radius is None:
        size = Fraction(1, 10 ** (digits // 2))
        rad = tuple(size * max(Fraction(1), abs(v)) for v in u0)
    else:
        rad = tuple(parse_rational(v) for v in radius)
    return ODECandidate(tuple(k * h for k in range(steps + 1)), tuple(pieces),
                        frame=tuple(frames), radius=rad, decay=tuple(lam))


def fit_frame_witness(problem: ODEProblem, theta: Sequence[Fraction | int | str], *,
                      per_unit: int = 8,
                      ladder: Sequence[tuple[int, int]] = ((8, 12), (10, 14), (12, 16), (16, 20),
                                                           (20, 26)),
                      radius: Sequence[Fraction | int | str] | None = None,
                      decay: Sequence[Fraction | int | str] | None = None,
                      frame_start: Sequence[Sequence[Fraction | int | str]] | None = None,
                      depth: int = 6) -> tuple[ODECandidate, Report]:
    """Try (degree, digits) pairs in turn; return the first candidate the checker accepts,
    or the last one tried with its report."""
    out = None
    for degree, digits in ladder:
        cand = frame_candidate(problem, theta, per_unit=per_unit, degree=degree, digits=digits,
                               radius=radius, decay=decay, frame_start=frame_start)
        out = cand, check_witness_ode(problem, theta, cand, depth=depth)
        if out[1].verdict is not Verdict.INCONCLUSIVE:
            break
    assert out is not None
    return out
