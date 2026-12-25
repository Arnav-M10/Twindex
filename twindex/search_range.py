"""Search for a proof of the range of one parameter over all parameters that fit the data.

The outer side is a paving that excludes everything below and above two numbers; the inner side
is a pair of parameter vectors that fit. Nothing here is trusted: ``parameter_range`` returns
only certificates that the exact checker accepted.
"""
from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from scipy.optimize import brentq

from .checker import check_certificate
from .ode import ODEProblem, make_certificate_ode
from .ode_bounds import make_certificate_bounds_ode
from .parallel import check_parallel
from .search_limit import _decimal, _witness_candidate, numerical_best_fit, refute

__all__ = ["ParameterRange", "parameter_range"]


@dataclass
class ParameterRange:
    """Proved range of a parameter over all vectors of the box that meet every bound."""

    lower: Fraction                    # nothing below fits; the end of the box if ``not cut[0]``
    upper: Fraction                    # nothing above fits; the end of the box if ``not cut[1]``
    cut: tuple[bool, bool]             # whether a proof improves on each end of the box
    reaches: tuple[bool, bool]         # whether, numerically, the fits reach that end of the box
    first: tuple[Fraction, ...] | None      # these two fit, near the two ends
    second: tuple[Fraction, ...] | None
    outer: dict[str, Any] | None
    inner: dict[str, Any] | None
    boxes: int
    seconds: float
    empty: bool = False                # proved: nothing in the box fits


def _cut(problem: ODEProblem, at: Fraction, side: int) -> ODEProblem:
    """The problem on the part of the box beyond ``at``, below it (side 0) or above it (1)."""
    box = list(problem.box)
    low, high = box[problem.target]
    box[problem.target] = (low, at) if side == 0 else (at, high)
    return ODEProblem(problem.model, problem.measurements, problem.epsilon, box,
                      problem.target, problem.noise)


def _shift(node: dict[str, Any], by: int) -> dict[str, Any]:
    if "split" in node:
        return {**node, "children": [_shift(c, by) for c in node["children"]]}
    return {**node, "candidate": node["candidate"] + by} if "candidate" in node else node


def _edge(problem: ODEProblem, side: int, start: tuple[float, ...], seed: int
          ) -> tuple[float, tuple[float, ...]] | None:
    """Numerical end of the range and a vector there, or None if it is the end of the box."""
    j = problem.target
    end = float(problem.box[j][side])
    seen = [start]

    def excess(at: float) -> float:
        # the smallest misfit beyond ``at``, minus one; it grows towards the end of the box
        value, x = numerical_best_fit(_cut(problem, Fraction(at), side), samples=20, starts=2,
                                      seed=seed, guess=seen[-3:])
        seen.append(x)
        return min(value, 1e6) - 1

    if start[j] == end or excess(end) <= 0:
        return None
    at = float(brentq(excess, start[j], end, xtol=1e-13 * abs(end - start[j]), rtol=1e-14))
    excess(at)
    return at, seen[-1]


def parameter_range(problem: ODEProblem, *, digits: int = 3, workers: int = 1,
                    max_seconds: float = 3600, seed: int = 0,
                    progress: Callable[[str], None] | None = None) -> ParameterRange:
    """Enclose the range of the parameter ``problem.target`` over all vectors that fit.

    ``digits`` sets the distance between the outer and the inner range: about ``10**-digits``
    times the width of the range at each end.
    """
    if problem.horizon <= 0:
        raise ValueError("the search needs a measurement after t = 0")
    begin, j, boxes = time.time(), problem.target, 0
    say = progress or (lambda _: None)
    ends = problem.box[j]
    value, best = numerical_best_fit(problem, seed=seed)
    if value >= 1:
        say(f"numerically nothing fits (best misfit {value:.6g} bounds); proving it")
        found = refute(problem, workers=workers, max_seconds=max_seconds, progress=progress,
                       near=best)
        boxes += found.boxes
        if found.fit is None:
            empty = found.certificate is not None
            return ParameterRange(*ends, (False, False), (False, False), None, None,
                                  found.certificate, None, boxes, time.time() - begin, empty)
        best = found.fit
    edges = [_edge(problem, side, best, seed) for side in (0, 1)]
    outer: list[Fraction] = list(ends)
    proofs: list[dict[str, Any] | None] = [None, None]
    points: list[tuple[Fraction, ...] | None] = [None, None]
    for side in (0, 1):
        left = max_seconds - (time.time() - begin)
        for _ in range(4):
            spot = [e[0] if e else float(v) for e, v in zip(edges, ends, strict=True)]
            width = spot[1] - spot[0]
            step = (width or abs(spot[0]) or 1.) * 10. ** -digits
            edge = edges[side]
            if edge is None:
                break
            sign = 1 if side else -1
            at = _decimal(edge[0] + sign * step / 2, step, side == 1)
            if not ends[0] < at < ends[1]:
                break                          # closer to the end of the box than asked for
            say(f"proving that nothing {'above' if side else 'below'} {float(at)} fits")
            part = _cut(problem, at, side)
            value, near = numerical_best_fit(part, samples=20, starts=2, seed=seed,
                                             guess=[edge[1]])
            found = refute(part, workers=workers, max_seconds=left / (2 - side), near=near,
                           progress=progress)
            boxes += found.boxes
            if found.fit is None:
                if found.certificate is not None:
                    outer[side], proofs[side] = at, found.certificate
                break
            edges[side] = _edge(problem, side, found.fit, seed)    # met a fit further out
        spot = [e[0] if e else float(v) for e, v in zip(edges, ends, strict=True)]
        step = ((spot[1] - spot[0]) or abs(spot[0]) or 1.) * 10. ** -digits
        for shift in (step / 2, 2 * step):     # a vector that fits, just inside the edge
            at = Fraction(ends[side]) if edges[side] is None else _decimal(
                spot[side] + (-shift if side else shift), step, side == 0)
            if not ends[0] <= at <= ends[1]:
                continue
            guess = edges[side]
            value, x = numerical_best_fit(_cut(problem, at, side), samples=20, starts=2,
                                          seed=seed, guess=[guess[1] if guess else best])
            theta = tuple(min(max(Fraction(v).limit_denominator(10 ** (digits + 8)), lo), hi)
                          for v, (lo, hi) in zip(x, problem.box, strict=True))
            if value < 1 and _witness_candidate(problem, theta) is not None:
                points[side] = theta
                break
    trees, candidates = [], []
    for proof in proofs:
        trees.append(None if proof is None else _shift(proof["paving"], len(candidates)))
        candidates += [] if proof is None else proof["candidates"]
    tree: dict[str, Any] = {"status": "unresolved"}
    if trees[1] is not None:
        tree = {"split": j, "at": str(outer[1]), "children": [tree, trees[1]]}
    if trees[0] is not None:
        tree = {"split": j, "at": str(outer[0]), "children": [trees[0], tree]}
    certificate = None
    if candidates:
        certificate = {**make_certificate_bounds_ode(problem, [], tree, outer[1] - outer[0]),
                       "candidates": candidates}
        report = check_parallel(certificate, workers=workers)
        if report.verdict.value != "VALID":
            raise RuntimeError(f"the checker did not accept the range: {report.reasons}")
    inner, (first, second) = None, points
    if first is not None and second is not None and first[j] < second[j]:
        held = [(v, _witness_candidate(problem, v)) for v in (first, second)]
        inner = make_certificate_ode(problem, held, second[j] - first[j])
        if check_certificate(inner).verdict.value != "VALID":
            inner = None
    if inner is None:
        first = second = None
    return ParameterRange(outer[0], outer[1], (trees[0] is not None, trees[1] is not None),
                          (edges[0] is None, edges[1] is None), first, second, certificate, inner,
                          boxes, time.time() - begin)
