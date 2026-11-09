"""Validated-forward interface and a backend-agnostic witness/pair verifier (trusted).

A *pointwise backend* proves, for one parameter value theta and its proof
payload (a candidate solution), that each observation's model prediction lies
in an exact interval: ``F_i(theta) in [c_i - r_i, c_i + r_i]``. The backend owns
its theorem (barrier, tube, ...) and every precondition (boundary data,
existence, prior membership). It returns enclosures or a non-VALID Report.

The shared verifier then decides, for every backend alike:

* compatible at observation i   iff  |c_i - y_i| + r_i <= b_i,
* proved incompatible at i      iff  |c_i - y_i| - r_i >  b_i  (strict),
* pair: both witnesses compatible and |theta_k - theta'_k| >= the claimed gap.

These are the only places the witness and pair semantics live. A new backend
supplies enclosures and inherits the verdict logic, which is tested once.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any, Protocol

from .checker import Report, Verdict, check_witness
from .ir import Enclosure, Observation, SharedProblem
from .model import Problem, barrier
from .mpoly import ExpressionError, evaluate_rational
from .ode import ODECandidate, ODEProblem, check_witness_ode
from .poly import Poly
from .rational import format_rational, parse_rational

__all__ = ["PointwiseBackend", "decide_witness", "decide_pair", "PDE1DBackend",
           "ODEBackend"]


class PointwiseBackend(Protocol):
    """What a certified forward model must provide."""

    theorem_id: str

    def shared(self) -> SharedProblem: ...

    def enclose(self, theta: Sequence[Fraction], proof: Any
                ) -> tuple[Enclosure, ...] | Report: ...


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def decide_witness(backend: PointwiseBackend, theta: Sequence[Fraction | int | str],
                   proof: Any) -> Report:
    """Shared verdict for 'theta is compatible with every observation'."""
    try:
        th = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as err:
        return Report(Verdict.INVALID, (f"theta: {err}",))
    shared = backend.shared()
    if not shared.contains(th):
        return Report(Verdict.INVALID, ("theta has the wrong length or lies outside the prior",))
    enc = backend.enclose(th, proof)
    if isinstance(enc, Report):
        return enc                        # the backend's own precondition failed
    by_id = {e.id: e for e in enc}
    if set(by_id) != {o.id for o in shared.observations} or len(by_id) != len(enc):
        return Report(Verdict.INVALID, ("backend did not enclose exactly the observations",))
    inside, outside, rows = True, [], []
    for obs in shared.observations:
        e = by_id[obs.id]
        dev = abs(e.center - obs.value)
        if dev + e.radius > obs.bound:
            inside = False
        if dev - e.radius > obs.bound:
            outside.append(obs.id)
        rows.append({"id": obs.id, "deviation": _fmt(dev), "radius": _fmt(e.radius),
                     "bound": _fmt(obs.bound)})
    details: dict[str, Any] = {"theorem": backend.theorem_id, "observations": rows}
    if outside:
        return Report(Verdict.INVALID, (f"proved incompatible at {', '.join(outside)}",), details,
                      code="INVALID_FALSE_CLAIM")
    if inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("enclosures too wide to decide",), details)


def decide_pair(backend: PointwiseBackend, w1: tuple[Sequence[Fraction], Any],
                w2: tuple[Sequence[Fraction], Any], claimed_gap: Fraction | int | str,
                target_expr: str | None = None, names: Sequence[str] = ()) -> Report:
    """Shared verdict for 'two compatible parameters differ by >= gap in the target'.

    The target is the prior coordinate ``target``, or the exact rational
    expression ``target_expr`` over the parameter ``names``.
    """
    try:
        gap = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError, IndexError) as err:
        return Report(Verdict.INVALID, (f"pair: {err}",))
    k = backend.shared().target
    if target_expr is not None:
        if len(names) != len(t1) or len(names) != len(t2):
            return Report(Verdict.INVALID, ("parameter names do not match theta",),
                          code="INVALID_MALFORMED")
        try:
            actual = abs(evaluate_rational(target_expr, dict(zip(names, t1, strict=True)))
                         - evaluate_rational(target_expr, dict(zip(names, t2, strict=True))))
        except ExpressionError as err:
            return Report(Verdict.INVALID, (f"target expression: {err}",),
                          code="INVALID_MALFORMED")
    elif len(t1) <= k or len(t2) <= k:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",),
                      code="INVALID_MALFORMED")
    else:
        actual = abs(t1[k] - t2[k])
    if gap < 0 or actual < gap:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",),
                      code="INVALID_FALSE_CLAIM")
    r1, r2 = decide_witness(backend, t1, w1[1]), decide_witness(backend, t2, w2[1])
    details = {"witnesses": [r1.to_dict(), r2.to_dict()], "actual_gap": _fmt(actual)}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in (r1.verdict, r2.verdict):
            return Report(worst, tuple(m for r in (r1, r2) if r.verdict is worst
                                       for m in r.reasons), details)
    gap_text = _fmt(actual)
    return Report(Verdict.VALID, (f"twins certified; target differs by {gap_text}",), details)


# -- backend adapters ------------------------------------------------------------------------
@dataclass(frozen=True)
class PDE1DBackend:
    """Theorem 2 (barrier): |u - p| <= rho x(1-x)/2 for the 1-D steady problem."""

    problem: Problem
    depth: int = 6
    theorem_id: str = "THEORY.2:barrier-1d"

    def shared(self) -> SharedProblem:
        p = self.problem
        return SharedProblem(tuple(Observation(f"x={_fmt(x)}", y, p.epsilon)
                                   for x, y in zip(p.sensors, p.data, strict=True)),
                             p.box, p.target)

    def enclose(self, theta: Sequence[Fraction], proof: Any) -> tuple[Enclosure, ...] | Report:
        if not isinstance(proof, Poly):
            return Report(Verdict.INVALID, ("proof must be a Poly candidate",))
        native = check_witness(self.problem, theta, proof, self.depth)
        if "rho" not in native.details:      # malformed input or failed precondition
            return native
        rho = parse_rational(native.details["rho"])
        return tuple(Enclosure(f"x={_fmt(x)}", proof(x), rho * barrier(x))
                     for x in self.problem.sensors)


@dataclass(frozen=True)
class ODEBackend:
    """Theorems 11 and 12 (tube validation, certified polynomialization)."""

    problem: ODEProblem
    depth: int = 6
    theorem_id: str = "THEORY.11:ode-tube"

    def shared(self) -> SharedProblem:
        p = self.problem
        return SharedProblem(tuple(Observation(f"{name}@t={_fmt(t)}#{i}", y, p.bound(i))
                                   for i, (t, name, y) in enumerate(p.measurements)),
                             p.box, p.target)

    def enclose(self, theta: Sequence[Fraction], proof: Any) -> tuple[Enclosure, ...] | Report:
        if not isinstance(proof, ODECandidate):
            return Report(Verdict.INVALID, ("proof must be an ODECandidate",))
        native = check_witness_ode(self.problem, theta, proof, self.depth)
        rows = native.details.get("measurements")
        if not rows or len(rows) != len(self.problem.measurements):
            return native                    # tube failed or input malformed
        m = self.problem.model
        out = []
        for i, ((t, name, _), row) in enumerate(zip(self.problem.measurements, rows,
                                                    strict=True)):
            state = proof(t)
            obs = m.observable(name)
            center = obs({s: v for s, v in zip(m.states, state, strict=True)})
            out.append(Enclosure(f"{name}@t={_fmt(t)}#{i}", center,
                                 Fraction(row["error_bound"])))
        return tuple(out)
