"""Certified checks for the 2-D problem on the unit square (trusted core).

    -Laplace(u) + q(x, y; theta) f(u) = g   in (0, 1)^2,     u = 0 on the boundary,
    q(x, y; theta) = sum_{j,k} theta_jk B_j(x) B_k(y)   (tensor Bernstein, theta >= 0),
    f(u) = sum_m a_m u^m   (odd m, a_m >= 0),   g a polynomial in (x, y).

Barrier bound (THEORY Theorem 9): if p vanishes on the boundary and
|-Laplace(p) + q f(p) - g| <= rho on the square, then for every barrier w with
-Laplace(w) >= 1 and w >= 0 on the boundary, |u - p| <= rho w. We use the minimum
of three such barriers, x(1-x)/2, y(1-y)/2 and (x(1-x) + y(1-y))/4, pointwise.

Corner compatibility: any polynomial vanishing on the boundary has Laplace(p) = 0 at
the four corners, so the residual there equals -g(corner). Sources with g != 0 at a
corner therefore force rho >= |g(corner)| (the true solution is not smooth there),
which can prevent certification at small noise bounds. For small residuals, use
sources that vanish at the corners; the default g = 16 x(1-x) y(1-y) vanishes
on the whole boundary.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb
from typing import Any

from .checker import Report, Verdict
from .model import ProblemError, _nonlinearity
from .poly import Poly
from .poly2 import Poly2, sup_abs_bound2
from .rational import format_rational, parse_rational

__all__ = [
    "Model2", "Problem2", "barrier2", "check_witness2", "check_pair2",
    "Certificate2Error", "parse_certificate2", "check_certificate2", "make_certificate2",
]

_X = Poly.x()
_ONE_MINUS_X = Poly([1, -1])


def _basis(d: int) -> tuple[Poly, ...]:
    return tuple((_X**j * _ONE_MINUS_X ** (d - j)).scale(comb(d, j)) for j in range(d + 1))


@dataclass(frozen=True)
class Model2:
    """Coefficient degrees (dx, dy), source g and nonlinearity; zero Dirichlet data."""

    degree_x: int = 1
    degree_y: int = 1
    # Default source vanishes on the boundary: corner compatibility (see module docstring)
    source: Poly2 = field(default_factory=lambda: (
        (Poly2.x() - Poly2.x() ** 2) * (Poly2.y() - Poly2.y() ** 2)).scale(16))
    nonlinearity: tuple[tuple[int, Fraction], ...] = ((3, Fraction(1)),)

    def __post_init__(self) -> None:
        for name in ("degree_x", "degree_y"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, int) or not 0 <= v <= 10:
                raise ProblemError(f"{name} must be an int in 0..10")
        if not isinstance(self.source, Poly2):
            raise ProblemError("source must be a Poly2")
        object.__setattr__(self, "nonlinearity", _nonlinearity(self.nonlinearity))

    @property
    def num_params(self) -> int:
        return (self.degree_x + 1) * (self.degree_y + 1)

    def q(self, theta: Sequence[Fraction]) -> Poly2:
        """q = sum theta_{j*(dy+1)+k} B_j(x) B_k(y)  (row-major over j, k)."""
        t = [parse_rational(v) for v in theta]
        if len(t) != self.num_params:
            raise ProblemError(f"theta must have {self.num_params} entries")
        bx, by = _basis(self.degree_x), _basis(self.degree_y)
        out = Poly2()
        idx = 0
        for j in range(self.degree_x + 1):
            for k in range(self.degree_y + 1):
                if t[idx]:
                    out = out + (Poly2.from_x(bx[j]) * Poly2.from_y(by[k])).scale(t[idx])
                idx += 1
        return out

    def f_of(self, p: Poly2) -> Poly2:
        out = Poly2()
        for m, a in self.nonlinearity:
            out = out + (p**m).scale(a)
        return out

    def residual(self, p: Poly2, theta: Sequence[Fraction]) -> Poly2:
        return -p.laplacian() + self.q(theta) * self.f_of(p) - self.source


@dataclass(frozen=True)
class Problem2:
    sensors: tuple[tuple[Fraction, Fraction], ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    model: Model2 = field(default_factory=Model2)

    def __post_init__(self) -> None:
        if not isinstance(self.model, Model2):
            raise ProblemError("model must be a Model2")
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
        if not sensors or len(data) != len(sensors):
            raise ProblemError("need one datum per sensor and at least one sensor")
        if len(set(sensors)) != len(sensors):
            raise ProblemError("sensors must be distinct")
        if any(not (0 < a < 1 and 0 < b < 1) for a, b in sensors):
            raise ProblemError("sensors must lie in the open square")
        if not eps > 0:
            raise ProblemError("epsilon must be positive")
        if len(box) != self.model.num_params:
            raise ProblemError(f"box must have {self.model.num_params} intervals")
        if any(lo < 0 or lo > hi for lo, hi in box):
            raise ProblemError("box intervals must satisfy 0 <= lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int) or not (
            0 <= self.target < self.model.num_params
        ):
            raise ProblemError("invalid target index")


def barrier2(x: Fraction, y: Fraction) -> Fraction:
    """min of three barriers with -Laplace(w) = 1, w >= 0 on the boundary."""
    ax, ay = x * (1 - x), y * (1 - y)
    return min(ax / 2, ay / 2, (ax + ay) / 4)


def _vanishes_on_boundary(p: Poly2) -> bool:
    c = p.coeffs
    if not c:
        return True
    rows, cols = len(c), len(c[0])
    at_x0 = all(v == 0 for v in c[0])                                   # p(0, y) = 0
    at_x1 = all(sum(c[i][j] for i in range(rows)) == 0 for j in range(cols))  # p(1, y) = 0
    at_y0 = all(c[i][0] == 0 for i in range(rows))                      # p(x, 0) = 0
    at_y1 = all(sum(row) == 0 for row in c)                             # p(x, 1) = 0
    return at_x0 and at_x1 and at_y0 and at_y1


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def check_witness2(problem: Problem2, theta: Sequence[Fraction | int | str], p: Poly2,
                   depth: int = 3) -> Report:
    """Claim: theta is in C_y for the 2-D problem."""
    if not isinstance(problem, Problem2) or not isinstance(p, Poly2):
        return Report(Verdict.INVALID, ("problem must be a Problem2 and p a Poly2",))
    try:
        t = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"theta: {e}",))
    if len(t) != problem.model.num_params:
        return Report(Verdict.INVALID, ("theta has the wrong length",))
    if any(not (lo <= v <= hi) for v, (lo, hi) in zip(t, problem.box, strict=True)):
        return Report(Verdict.INVALID, ("theta lies outside the prior box",))
    if not _vanishes_on_boundary(p):
        return Report(Verdict.INVALID, ("p must vanish exactly on the boundary of the square",))
    rho = sup_abs_bound2(problem.model.residual(p, t), depth)
    all_inside, outside, rows = True, [], []
    for i, ((x, y), d) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        dev = abs(p(x, y) - d)
        s = rho * barrier2(x, y)
        if dev + s > problem.epsilon:
            all_inside = False
        if dev - s > problem.epsilon:
            outside.append(i)
        rows.append({"x": _fmt(x), "y": _fmt(y), "deviation": _fmt(dev), "error_bound": _fmt(s)})
    details: dict[str, Any] = {"rho": _fmt(rho), "sensors": rows}
    if outside:
        return Report(Verdict.INVALID, ("proved incompatible at some sensor",), details,
                      code="INVALID_FALSE_CLAIM")
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("residual bound too large to decide",), details)


def check_pair2(problem: Problem2, w1: tuple[Sequence[Fraction], Poly2],
                w2: tuple[Sequence[Fraction], Poly2], claimed_gap: Fraction | int | str,
                depth: int = 3) -> Report:
    """Claim: both thetas are in C_y and |theta_k - theta'_k| >= claimed_gap."""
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
    r1, r2 = check_witness2(problem, *w1, depth=depth), check_witness2(problem, *w2, depth=depth)
    verdicts = {r1.verdict, r2.verdict}
    details = {"witnesses": [r1.to_dict(), r2.to_dict()], "actual_gap": _fmt(abs(t1[k] - t2[k]))}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in verdicts:
            return Report(worst, tuple(m for r in (r1, r2) if r.verdict is worst
                                       for m in r.reasons), details)
    return Report(Verdict.VALID, (f"twins certified; D_Q(y) >= {_fmt(abs(t1[k] - t2[k]))}",),
                  details)


# ---- certificates (JSON) -------------------------------------------------------------

FORMAT2 = "twindex-certificate"
KINDS2 = ("witness2", "pair2")
_PROBLEM2_KEYS = {"sensors", "data", "epsilon", "box", "target", "model"}
_MODEL2_KEYS = {"degree_x", "degree_y", "source", "nonlinearity"}


class Certificate2Error(ValueError):
    """Malformed 2-D certificate."""


def _rat(v: Any, where: str) -> Fraction:
    if not isinstance(v, str):
        raise Certificate2Error(f"{where} must be a string rational")
    try:
        return parse_rational(v)
    except (TypeError, ValueError) as e:
        raise Certificate2Error(f"{where}: {e}") from None


def _grid(v: Any, where: str) -> Poly2:
    if not isinstance(v, list) or not v or not all(isinstance(r, list) and r for r in v):
        raise Certificate2Error(f"{where} must be a nonempty array of nonempty rows")
    if len(v) > 121 or any(len(r) > 121 for r in v):
        raise Certificate2Error(f"{where} exceeds the degree limit 120")
    return Poly2([[_rat(c, f"{where}[{i}][{j}]") for j, c in enumerate(r)]
                  for i, r in enumerate(v)])


def _keys(m: Any, allowed: set[str], required: set[str], where: str) -> dict[str, Any]:
    if not isinstance(m, dict):
        raise Certificate2Error(f"{where} must be an object")
    if set(m) - allowed:
        raise Certificate2Error(f"unknown key(s) in {where}: {sorted(set(m) - allowed)}")
    if required - set(m):
        raise Certificate2Error(f"missing key(s) in {where}: {sorted(required - set(m))}")
    return m


def parse_certificate2(obj: Any) -> tuple[str, Problem2, list[tuple[tuple[Fraction, ...], Poly2]],
                                          Fraction | None]:
    """Validate a 2-D certificate dict; return (kind, problem, witnesses, gap)."""
    m = _keys(obj, {"format", "version", "kind", "problem", "witnesses", "claim", "provenance"},
              {"format", "version", "kind", "problem", "witnesses"}, "certificate")
    if m["format"] != FORMAT2 or m["version"] != 2 or type(m["version"]) is not int:
        raise Certificate2Error("format/version must be twindex-certificate / 2")
    kind = m["kind"]
    if kind not in KINDS2:
        raise Certificate2Error(f"kind must be one of {KINDS2}")
    pr = _keys(m["problem"], _PROBLEM2_KEYS, _PROBLEM2_KEYS - {"target"}, "problem")
    md = _keys(pr["model"], _MODEL2_KEYS, _MODEL2_KEYS, "problem.model")
    terms = []
    if not isinstance(md["nonlinearity"], list):
        raise Certificate2Error("problem.model.nonlinearity must be an array")
    for i, t in enumerate(md["nonlinearity"]):
        tm = _keys(t, {"power", "coefficient"}, {"power", "coefficient"}, f"nonlinearity[{i}]")
        if isinstance(tm["power"], bool) or not isinstance(tm["power"], int):
            raise Certificate2Error("nonlinearity power must be an integer")
        terms.append((tm["power"], _rat(tm["coefficient"], f"nonlinearity[{i}].coefficient")))
    for name in ("degree_x", "degree_y"):
        if isinstance(md[name], bool) or not isinstance(md[name], int):
            raise Certificate2Error(f"problem.model.{name} must be an integer")
    try:
        model = Model2(md["degree_x"], md["degree_y"], _grid(md["source"], "source"),
                       tuple(terms))
        if (not isinstance(pr["sensors"], list) or
                any(not isinstance(s, list) or len(s) != 2 for s in pr["sensors"])):
            raise Certificate2Error("sensors must be arrays of exactly two coordinates")
        sensors = tuple((_rat(s[0], "sensor x"), _rat(s[1], "sensor y")) for s in pr["sensors"])
        if not isinstance(pr["data"], list):
            raise Certificate2Error("data must be an array")
        if (not isinstance(pr["box"], list) or
                any(not isinstance(b, list) or len(b) != 2 for b in pr["box"])):
            raise Certificate2Error("box must be arrays of exactly two endpoints")
        problem = Problem2(sensors, tuple(_rat(v, "data") for v in pr["data"]),
                           _rat(pr["epsilon"], "epsilon"),
                           tuple((_rat(a, "box"), _rat(b, "box")) for a, b in pr["box"]),
                           pr.get("target", 0), model)
    except (ProblemError, TypeError, ValueError, IndexError) as e:
        raise Certificate2Error(f"problem: {e}") from None
    ws = m["witnesses"]
    need = 1 if kind == "witness2" else 2
    if not isinstance(ws, list) or len(ws) != need:
        raise Certificate2Error(f"kind {kind} needs exactly {need} witness(es)")
    witnesses = []
    for i, w in enumerate(ws):
        wm = _keys(w, {"theta", "p"}, {"theta", "p"}, f"witnesses[{i}]")
        if not isinstance(wm["theta"], list):
            raise Certificate2Error("theta must be an array")
        witnesses.append((tuple(_rat(v, "theta") for v in wm["theta"]), _grid(wm["p"], "p")))
    gap = None
    if kind == "pair2":
        cl = _keys(m.get("claim"), {"gap"}, {"gap"}, "claim")
        gap = _rat(cl["gap"], "claim.gap")
    elif "claim" in m:
        raise Certificate2Error("witness2 takes no claim")
    return kind, problem, witnesses, gap


def check_certificate2(obj: Any, depth: int = 3) -> Report:
    try:
        kind, problem, ws, gap = parse_certificate2(obj)
    except Certificate2Error as e:
        return Report(Verdict.INVALID, (f"malformed certificate: {e}",))
    if kind == "witness2":
        return check_witness2(problem, *ws[0], depth=depth)
    assert gap is not None
    return check_pair2(problem, ws[0], ws[1], gap, depth=depth)


def _grid_out(p: Poly2) -> list[list[str]]:
    return [[_fmt(v) for v in row] for row in p.coeffs] or [["0"]]


def make_certificate2(problem: Problem2, witnesses: Sequence[tuple[Sequence[Fraction], Poly2]],
                      gap: Fraction | None = None,
                      provenance: dict[str, Any] | None = None) -> dict[str, Any]:
    kind = "pair2" if gap is not None else "witness2"
    md = problem.model
    d: dict[str, Any] = {
        "format": FORMAT2, "version": 2, "kind": kind,
        "problem": {
            "sensors": [[_fmt(x), _fmt(y)] for x, y in problem.sensors],
            "data": [_fmt(v) for v in problem.data],
            "epsilon": _fmt(problem.epsilon),
            "box": [[_fmt(a), _fmt(b)] for a, b in problem.box],
            "target": problem.target,
            "model": {"degree_x": md.degree_x, "degree_y": md.degree_y,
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
    return d
