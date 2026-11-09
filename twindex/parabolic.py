"""Certified checks for the 1-D time-dependent problem (trusted core).

    u_t - u_xx + q(x; theta) f(u) = g(x, t)   on (0, 1) x (0, 1],
    u(0, t) = u(1, t) = 0,     u(x, 0) = u0(x),
    q(x; theta) = sum_j theta_j B_j(x)  (theta >= 0),   f(u) = sum_m a_m u^m (odd m, a_m >= 0).

Time is scaled to [0, 1]. Barrier bound (THEORY Theorem 10): if a polynomial
p(x, t) satisfies the boundary and initial data EXACTLY and
|p_t - p_xx + q f(p) - g| <= rho on [0,1]^2, then |u - p| <= rho * min(t, x(1-x)/2).

Corner compatibility: p(0, t) = 0 forces p_t(0, 0) = 0, so the residual at (0, 0)
is -u0''(0) + q f(0) - g(0, 0) = -(u0''(0) + g(0, 0)); likewise at (1, 0). Data
with u0''(c) + g(c, 0) != 0 at c = 0 or 1 force rho >= that value.
Higher-order conditions (for g = 0 and f'(0) = 0, the fourth derivative of u0
must vanish at the ends, since u_xxt = 0 there) control how fast polynomial candidates converge; the
default initial data satisfy both orders.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any

from .checker import Report, Verdict
from .model import ProblemError, _nonlinearity, bernstein_basis
from .poly import Poly
from .poly2 import Poly2, sup_abs_bound2
from .rational import format_rational, parse_rational

__all__ = ["HeatModel", "HeatProblem", "barrier_heat", "check_witness_heat",
           "check_pair_heat", "CertificateHeatError", "parse_certificate_heat",
           "check_certificate_heat", "make_certificate_heat"]


@dataclass(frozen=True)
class HeatModel:
    """Coefficient degree d (d + 1 parameters), source g(x, t), initial data u0(x)."""

    degree: int = 3
    source: Poly2 = field(default_factory=lambda: Poly2())
    # x - 5/3 x^3 + x^5 - 1/3 x^6: zero at both ends, second and fourth derivatives
    # zero there, so two corner compatibility orders hold for g = 0 (see docstring).
    initial: Poly = field(default_factory=lambda: Poly(["0", "1", "0", "-5/3", "0", "1", "-1/3"]))
    nonlinearity: tuple[tuple[int, Fraction], ...] = ((3, Fraction(1)),)

    def __post_init__(self) -> None:
        if isinstance(self.degree, bool) or not isinstance(self.degree, int) or not (
            0 <= self.degree <= 20
        ):
            raise ProblemError("degree must be an int in 0..20")
        if not isinstance(self.source, Poly2) or not isinstance(self.initial, Poly):
            raise ProblemError("source must be a Poly2 and initial a Poly")
        if self.initial(0) != 0 or self.initial(1) != 0:
            raise ProblemError("initial data must vanish at x = 0 and x = 1")
        object.__setattr__(self, "nonlinearity", _nonlinearity(self.nonlinearity))

    @property
    def num_params(self) -> int:
        return self.degree + 1

    def q(self, theta: Sequence[Fraction]) -> Poly2:
        t = [parse_rational(v) for v in theta]
        if len(t) != self.num_params:
            raise ProblemError(f"theta must have {self.num_params} entries")
        out = Poly()
        for tj, bj in zip(t, bernstein_basis(self.degree), strict=True):
            out = out + bj.scale(tj)
        return Poly2.from_x(out)

    def residual(self, p: Poly2, theta: Sequence[Fraction]) -> Poly2:
        fp = Poly2()
        for m, a in self.nonlinearity:
            fp = fp + (p**m).scale(a)
        return p.dy() - p.dx().dx() + self.q(theta) * fp - self.source


@dataclass(frozen=True)
class HeatProblem:
    """Space-time sensors (x_i, t_i) with x in (0,1), t in (0,1]."""

    sensors: tuple[tuple[Fraction, Fraction], ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    model: HeatModel = field(default_factory=HeatModel)

    def __post_init__(self) -> None:
        if not isinstance(self.model, HeatModel):
            raise ProblemError("model must be a HeatModel")
        try:
            sensors = tuple((parse_rational(a), parse_rational(b)) for a, b in self.sensors)
            data = tuple(parse_rational(v) for v in self.data)
            eps = parse_rational(self.epsilon)
            box = tuple((parse_rational(a), parse_rational(b)) for a, b in self.box)
        except (TypeError, ValueError) as e:
            raise ProblemError(f"invalid problem field: {e}") from None
        object.__setattr__(self, "sensors", sensors)
        object.__setattr__(self, "data", data)
        object.__setattr__(self, "epsilon", eps)
        object.__setattr__(self, "box", box)
        if not sensors or len(data) != len(sensors) or len(set(sensors)) != len(sensors):
            raise ProblemError("need distinct sensors and one datum per sensor")
        if any(not (0 < x < 1 and 0 < t <= 1) for x, t in sensors):
            raise ProblemError("sensors need 0 < x < 1 and 0 < t <= 1")
        if not eps > 0:
            raise ProblemError("epsilon must be positive")
        if len(box) != self.model.num_params or any(lo < 0 or lo > hi for lo, hi in box):
            raise ProblemError("box needs one interval per parameter with 0 <= lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int) or not (
            0 <= self.target < self.model.num_params
        ):
            raise ProblemError("invalid target index")


def barrier_heat(x: Fraction, t: Fraction) -> Fraction:
    """min(t, x(1-x)/2): each satisfies w_t - w_xx = 1 with w >= 0 on the parabolic boundary."""
    return min(t, x * (1 - x) / 2)


def _data_ok(p: Poly2, initial: Poly) -> str | None:
    c = p.coeffs
    if not c:
        return None if not initial.coeffs else "p(x, 0) must equal the initial data"
    cols = len(c[0])
    if any(v != 0 for v in c[0]):                                          # p(0, t) = 0
        return "p(0, t) must vanish identically"
    if any(sum(c[i][j] for i in range(len(c))) != 0 for j in range(cols)):  # p(1, t) = 0
        return "p(1, t) must vanish identically"
    if Poly([row[0] for row in c]) != initial:                              # p(x, 0) = u0
        return "p(x, 0) must equal the initial data exactly"
    return None


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def check_witness_heat(problem: HeatProblem, theta: Sequence[Fraction | int | str], p: Poly2,
                       depth: int = 3) -> Report:
    """Claim: theta is in C_y for the time-dependent problem."""
    if not isinstance(problem, HeatProblem) or not isinstance(p, Poly2):
        return Report(Verdict.INVALID, ("problem must be a HeatProblem and p a Poly2",))
    try:
        t = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"theta: {e}",))
    if len(t) != problem.model.num_params or any(
        not (lo <= v <= hi) for v, (lo, hi) in zip(t, problem.box, strict=True)
    ):
        return Report(Verdict.INVALID, ("theta has the wrong length or lies outside the box",))
    bad = _data_ok(p, problem.model.initial)
    if bad:
        return Report(Verdict.INVALID, (bad,))
    rho = sup_abs_bound2(problem.model.residual(p, t), depth)
    all_inside, outside, rows = True, [], []
    for i, ((x, tt), d) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        dev = abs(p(x, tt) - d)
        s = rho * barrier_heat(x, tt)
        if dev + s > problem.epsilon:
            all_inside = False
        if dev - s > problem.epsilon:
            outside.append(i)
        rows.append({"x": _fmt(x), "t": _fmt(tt), "deviation": _fmt(dev), "error_bound": _fmt(s)})
    details: dict[str, Any] = {"rho": _fmt(rho), "sensors": rows}
    if outside:
        return Report(Verdict.INVALID, ("proved incompatible at some sensor",), details,
                      code="INVALID_FALSE_CLAIM")
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("residual bound too large to decide",), details)


def check_pair_heat(problem: HeatProblem, w1: tuple[Sequence[Fraction], Poly2],
                    w2: tuple[Sequence[Fraction], Poly2], claimed_gap: Fraction | int | str,
                    depth: int = 3) -> Report:
    if not isinstance(problem, HeatProblem):
        return Report(Verdict.INVALID, ("problem must be a HeatProblem",))
    if any(not isinstance(w, (tuple, list)) or len(w) != 2 for w in (w1, w2)):
        return Report(Verdict.INVALID, ("each witness must be a (theta, p) pair",))
    try:
        gap = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"pair: {e}",))
    k = problem.target
    if gap < 0 or len(t1) <= k or len(t2) <= k or abs(t1[k] - t2[k]) < gap:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",),
                      code=("INVALID_MALFORMED" if len(t1) <= k or len(t2) <= k
                            else "INVALID_FALSE_CLAIM"))
    r1 = check_witness_heat(problem, *w1, depth=depth)
    r2 = check_witness_heat(problem, *w2, depth=depth)
    details = {"witnesses": [r1.to_dict(), r2.to_dict()], "actual_gap": _fmt(abs(t1[k] - t2[k]))}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in (r1.verdict, r2.verdict):
            return Report(worst, tuple(m for r in (r1, r2) if r.verdict is worst
                                       for m in r.reasons), details)
    return Report(Verdict.VALID, (f"twins certified; D_Q(y) >= {_fmt(abs(t1[k] - t2[k]))}",),
                  details)


FORMAT_HEAT = "twindex-certificate"
KINDS_HEAT = ("witness_heat", "pair_heat")
_PROBLEM_HEAT_KEYS = {"sensors", "data", "epsilon", "box", "target", "model"}
_MODEL_HEAT_KEYS = {"coefficient_degree", "source", "initial", "nonlinearity"}


def _initial(v: Any) -> Poly:
    if not isinstance(v, list) or not v or len(v) > 121:
        raise CertificateHeatError("initial must be a nonempty coefficient array of degree <= 120")
    return Poly([_rat(c, "initial") for c in v])


class CertificateHeatError(ValueError):
    """Malformed heat certificate."""


def _rat(v: Any, where: str) -> Fraction:
    if not isinstance(v, str):
        raise CertificateHeatError(f"{where} must be a string rational")
    try:
        return parse_rational(v)
    except (TypeError, ValueError) as e:
        raise CertificateHeatError(f"{where}: {e}") from None


def _grid(v: Any, where: str) -> Poly2:
    if not isinstance(v, list) or not v or not all(isinstance(r, list) and r for r in v):
        raise CertificateHeatError(f"{where} must be a nonempty array of nonempty rows")
    if len(v) > 121 or any(len(r) > 121 for r in v):
        raise CertificateHeatError(f"{where} exceeds the degree limit 120")
    return Poly2([[_rat(c, f"{where}[{i}][{j}]") for j, c in enumerate(r)]
                  for i, r in enumerate(v)])


def _keys(m: Any, allowed: set[str], required: set[str], where: str) -> dict[str, Any]:
    if not isinstance(m, dict):
        raise CertificateHeatError(f"{where} must be an object")
    if set(m) - allowed:
        raise CertificateHeatError(f"unknown key(s) in {where}: {sorted(set(m) - allowed)}")
    if required - set(m):
        raise CertificateHeatError(f"missing key(s) in {where}: {sorted(required - set(m))}")
    return m


def parse_certificate_heat(
    obj: Any,
) -> tuple[str, HeatProblem, list[tuple[tuple[Fraction, ...], Poly2]], Fraction | None]:
    """Validate a heat certificate dict; return (kind, problem, witnesses, gap)."""
    m = _keys(obj, {"format", "version", "kind", "problem", "witnesses", "claim", "provenance"},
              {"format", "version", "kind", "problem", "witnesses"}, "certificate")
    if m["format"] != FORMAT_HEAT or m["version"] != 2 or type(m["version"]) is not int:
        raise CertificateHeatError("format/version must be twindex-certificate / 2")
    kind = m["kind"]
    if kind not in KINDS_HEAT:
        raise CertificateHeatError(f"kind must be one of {KINDS_HEAT}")
    pr = _keys(m["problem"], _PROBLEM_HEAT_KEYS, _PROBLEM_HEAT_KEYS - {"target"}, "problem")
    md = _keys(pr["model"], _MODEL_HEAT_KEYS, _MODEL_HEAT_KEYS, "problem.model")
    terms = []
    if not isinstance(md["nonlinearity"], list):
        raise CertificateHeatError("problem.model.nonlinearity must be an array")
    for i, t in enumerate(md["nonlinearity"]):
        tm = _keys(t, {"power", "coefficient"}, {"power", "coefficient"}, f"nonlinearity[{i}]")
        if isinstance(tm["power"], bool) or not isinstance(tm["power"], int):
            raise CertificateHeatError("nonlinearity power must be an integer")
        terms.append((tm["power"], _rat(tm["coefficient"], f"nonlinearity[{i}].coefficient")))
    for name in ("coefficient_degree",):
        if isinstance(md[name], bool) or not isinstance(md[name], int):
            raise CertificateHeatError(f"problem.model.{name} must be an integer")
    try:
        model = HeatModel(md["coefficient_degree"], _grid(md["source"], "source"),
                          _initial(md["initial"]), tuple(terms))
        if (not isinstance(pr["sensors"], list) or
                any(not isinstance(s, list) or len(s) != 2 for s in pr["sensors"])):
            raise CertificateHeatError("sensors must be arrays of exactly two coordinates")
        sensors = tuple((_rat(s[0], "sensor x"), _rat(s[1], "sensor t")) for s in pr["sensors"])
        if not isinstance(pr["data"], list):
            raise CertificateHeatError("data must be an array")
        if (not isinstance(pr["box"], list) or
                any(not isinstance(b, list) or len(b) != 2 for b in pr["box"])):
            raise CertificateHeatError("box must be arrays of exactly two endpoints")
        problem = HeatProblem(sensors, tuple(_rat(v, "data") for v in pr["data"]),
                           _rat(pr["epsilon"], "epsilon"),
                           tuple((_rat(a, "box"), _rat(b, "box")) for a, b in pr["box"]),
                           pr.get("target", 0), model)
    except (ProblemError, TypeError, ValueError, IndexError) as e:
        raise CertificateHeatError(f"problem: {e}") from None
    if "provenance" in m and not isinstance(m["provenance"], dict):
        raise CertificateHeatError("provenance must be an object")
    ws = m["witnesses"]
    need = 1 if kind == "witness_heat" else 2
    if not isinstance(ws, list) or len(ws) != need:
        raise CertificateHeatError(f"kind {kind} needs exactly {need} witness(es)")
    witnesses = []
    for i, w in enumerate(ws):
        wm = _keys(w, {"theta", "p"}, {"theta", "p"}, f"witnesses[{i}]")
        if not isinstance(wm["theta"], list):
            raise CertificateHeatError("theta must be an array")
        if len(wm["theta"]) != model.num_params:
            raise CertificateHeatError("theta must have one entry per parameter")
        witnesses.append((tuple(_rat(v, "theta") for v in wm["theta"]), _grid(wm["p"], "p")))
    gap = None
    if kind == "pair_heat":
        cl = _keys(m.get("claim"), {"gap"}, {"gap"}, "claim")
        gap = _rat(cl["gap"], "claim.gap")
        if gap < 0:
            raise CertificateHeatError("claim.gap must be nonnegative")
    elif "claim" in m:
        raise CertificateHeatError("witness_heat takes no claim")
    return kind, problem, witnesses, gap


def check_certificate_heat(obj: Any, depth: int = 3) -> Report:
    try:
        kind, problem, ws, gap = parse_certificate_heat(obj)
    except CertificateHeatError as e:
        return Report(Verdict.INVALID, (f"malformed certificate: {e}",))
    if kind == "witness_heat":
        return check_witness_heat(problem, *ws[0], depth=depth)
    assert gap is not None
    return check_pair_heat(problem, ws[0], ws[1], gap, depth=depth)


def _grid_out(p: Poly2) -> list[list[str]]:
    return [[_fmt(v) for v in row] for row in p.coeffs] or [["0"]]


def make_certificate_heat(
    problem: HeatProblem, witnesses: Sequence[tuple[Sequence[Fraction], Poly2]],
    gap: Fraction | None = None, provenance: dict[str, Any] | None = None,
) -> dict[str, Any]:
    kind = "pair_heat" if gap is not None else "witness_heat"
    md = problem.model
    d: dict[str, Any] = {
        "format": FORMAT_HEAT, "version": 2, "kind": kind,
        "problem": {
            "sensors": [[_fmt(x), _fmt(y)] for x, y in problem.sensors],
            "data": [_fmt(v) for v in problem.data],
            "epsilon": _fmt(problem.epsilon),
            "box": [[_fmt(a), _fmt(b)] for a, b in problem.box],
            "target": problem.target,
            "model": {"coefficient_degree": md.degree,
                      "initial": [_fmt(v) for v in md.initial.coeffs] or ["0"],
                      "source": _grid_out(md.source),
                      "nonlinearity": [{"power": m, "coefficient": _fmt(a)}
                                       for m, a in md.nonlinearity]},
        },
        "witnesses": [{"theta": [_fmt(parse_rational(v)) for v in t], "p": _grid_out(p)}
                      for t, p in witnesses],
    }
    if gap is not None:
        d["claim"] = {"gap": _fmt(parse_rational(gap))}
    if provenance:
        d["provenance"] = dict(provenance)
    parse_certificate_heat(d)
    return d
