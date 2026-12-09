"""Certificate JSON format v1: strict parsing, validation and construction (trusted core).

See docs/DESIGN.md section 6. Every number is a JSON string holding an exact
rational. Unknown keys are rejected so that typos cannot silently drop a field.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import Any

from .linalg import SingularMatrixError, exact_inverse
from .model import MAX_COEFFICIENT_DEGREE, V1_MODEL, Model, Problem, ProblemError
from .poly import Poly
from .rational import RationalError, format_rational, parse_rational

__all__ = [
    "FORMAT",
    "VERSION",
    "SUPPORTED_VERSIONS",
    "model_to_dict",
    "KINDS",
    "CertificateError",
    "Witness",
    "BoxClaim",
    "Certificate",
    "parse_certificate",
    "load_certificate",
    "read_certificate_json",
    "problem_to_dict",
    "witness_to_dict",
    "make_witness_certificate",
    "make_pair_certificate",
    "make_box_certificate",
    "make_paving_certificate",
    "dump_certificate",
    "PavingLeaf",
    "PavingSplit",
    "Paving",
    "MAX_PAVING_NODES",
    "MAX_PAVING_DEPTH",
]

FORMAT = "twindex-certificate"
#: Version written by this library. Version 1 (implicit v1 model) is still read.
VERSION = 2
SUPPORTED_VERSIONS = (1, 2)
KINDS = ("witness", "pair", "box", "paving")
_PROBLEM_KEYS = {"sensors", "data", "epsilon", "box", "target"}
_MODEL_KEYS = {"coefficient_degree", "source", "nonlinearity", "boundary"}
_TERM_KEYS = {"power", "coefficient"}
_WITNESS_KEYS = {"theta", "p"}
_BOX_KEYS = {"center", "half_width", "p", "sensitivities", "corners"}
_MAX_DEGREE = 400
MAX_PAVING_NODES = 200_000
MAX_PAVING_DEPTH = 200
_STATUSES = ("inside", "outside", "unresolved")


class CertificateError(ValueError):
    """The certificate is malformed (a structural or hypothesis violation)."""


def _typed_rationals(values: Any, where: str, length: int | None = None) -> tuple[Fraction, ...]:
    try:
        out = tuple(parse_rational(v) for v in values)
    except (TypeError, RationalError) as e:
        raise CertificateError(f"{where}: {e}") from None
    if length is not None and len(out) != length:
        raise CertificateError(f"{where} must have {length} entries")
    return out


def _typed_poly(p: Any, where: str) -> Poly:
    if not isinstance(p, Poly):
        raise CertificateError(f"{where} must be a Poly")
    if p.degree() > _MAX_DEGREE:
        raise CertificateError(f"{where} has degree above the limit {_MAX_DEGREE}")
    return p


@dataclass(frozen=True)
class Witness:
    theta: tuple[Fraction, ...]
    p: Poly

    def __post_init__(self) -> None:
        object.__setattr__(self, "theta", _typed_rationals(self.theta, "theta"))
        _typed_poly(self.p, "p")


@dataclass(frozen=True)
class BoxClaim:
    center: tuple[Fraction, ...]
    half_width: tuple[Fraction, ...]
    p: Poly | None
    status: str  # "inside" | "outside"
    sensitivities: tuple[Poly, ...] = ()  # optional affine family p + sum_j D_j s_j
    corners: tuple[Poly, Poly] | None = None  # monotone two-corner box (Theorem 6)

    def __post_init__(self) -> None:
        if (self.p is None) == (self.corners is None):
            raise CertificateError("a box needs exactly one of p and corners")
        if self.corners is not None:
            if self.sensitivities:
                raise CertificateError("a corners box takes no sensitivities")
            try:
                lo_p, hi_p = self.corners
            except (TypeError, ValueError):
                raise CertificateError("corners must be a pair of polynomials") from None
            object.__setattr__(self, "corners", (_typed_poly(lo_p, "box.corners[0]"),
                                                 _typed_poly(hi_p, "box.corners[1]")))
        sens = tuple(_typed_poly(s, f"box.sensitivities[{i}]")
                     for i, s in enumerate(self.sensitivities))
        object.__setattr__(self, "sensitivities", sens)
        object.__setattr__(self, "center", _typed_rationals(self.center, "center"))
        hw = _typed_rationals(self.half_width, "half_width")
        if any(h < 0 for h in hw):
            raise CertificateError("half_width entries must be nonnegative")
        object.__setattr__(self, "half_width", hw)
        if self.p is not None:
            _typed_poly(self.p, "box.p")
        if self.status not in ("inside", "outside"):
            raise CertificateError("status must be 'inside' or 'outside'")


@dataclass(frozen=True)
class PavingLeaf:
    status: str  # "inside" | "outside" | "unresolved"
    p: int | None  # index into Paving.candidates; None for unresolved
    s: tuple[int, ...] | None = None  # optional sensitivity candidate indices
    corners: tuple[int, int] | None = None  # monotone leaf: (lower-corner, upper-corner)

    def __post_init__(self) -> None:
        if self.status not in _STATUSES:
            raise CertificateError(f"leaf status must be one of {_STATUSES}")
        if self.status == "unresolved":
            if self.p is not None or self.s is not None or self.corners is not None:
                raise CertificateError("an unresolved leaf takes no candidate")
            return
        if self.corners is not None:
            if self.p is not None or self.s is not None:
                raise CertificateError("a corners leaf takes no p or s")
            cs = tuple(self.corners)
            if len(cs) != 2 or any(
                isinstance(i, bool) or not isinstance(i, int) or i < 0 for i in cs
            ):
                raise CertificateError("leaf corners must be two candidate indices")
            object.__setattr__(self, "corners", cs)
            return
        if self.p is None and self.s is None and self.status == "outside":
            return  # candidate-free outside leaf: valid only if it misses the prior
        if isinstance(self.p, bool) or not isinstance(self.p, int) or self.p < 0:
            raise CertificateError("leaf p must be a nonnegative candidate index")
        if self.s is not None:
            s = tuple(self.s)
            if any(isinstance(i, bool) or not isinstance(i, int) or i < 0 for i in s):
                raise CertificateError("leaf s must list nonnegative candidate indices")
            object.__setattr__(self, "s", s)


@dataclass(frozen=True)
class PavingSplit:
    axis: int
    at: Fraction
    left: PavingLeaf | PavingSplit
    right: PavingLeaf | PavingSplit

    def __post_init__(self) -> None:
        if isinstance(self.axis, bool) or not isinstance(self.axis, int):
            raise CertificateError("split axis must be an int")
        if not (0 <= self.axis <= MAX_COEFFICIENT_DEGREE):
            raise CertificateError(f"split axis must be in 0..{MAX_COEFFICIENT_DEGREE}")
        try:
            object.__setattr__(self, "at", parse_rational(self.at))
        except RationalError as e:
            raise CertificateError(f"split point: {e}") from None
        for child in (self.left, self.right):
            if not isinstance(child, (PavingLeaf, PavingSplit)):
                raise CertificateError("split children must be PavingLeaf or PavingSplit")


@dataclass(frozen=True)
class Transform:
    """Oriented paving coordinates: theta = origin + matrix @ phi, phi in the root box."""

    origin: tuple[Fraction, ...]
    matrix: tuple[tuple[Fraction, ...], ...]
    root: tuple[tuple[Fraction, Fraction], ...]
    inverse: tuple[tuple[Fraction, ...], ...] = ()

    def __post_init__(self) -> None:
        origin = _typed_rationals(self.origin, "transform.origin")
        n = len(origin)
        if n == 0:
            raise CertificateError("transform.origin must be nonempty")
        try:
            matrix = tuple(_typed_rationals(row, f"transform.matrix[{i}]", n)
                           for i, row in enumerate(self.matrix))
        except TypeError:
            raise CertificateError("transform.matrix must be a list of rows") from None
        if len(matrix) != n:
            raise CertificateError(f"transform.matrix must be {n} x {n}")
        root = []
        for i, iv in enumerate(self.root):
            lo, hi = _typed_rationals(iv, f"transform.root[{i}]", 2)
            if lo > hi:
                raise CertificateError("transform.root intervals must satisfy lo <= hi")
            root.append((lo, hi))
        if len(root) != n:
            raise CertificateError(f"transform.root must have {n} intervals")
        try:
            inverse = exact_inverse(matrix)
        except SingularMatrixError as e:
            raise CertificateError(f"transform.matrix: {e}") from None
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "matrix", matrix)
        object.__setattr__(self, "root", tuple(root))
        object.__setattr__(self, "inverse", inverse)


@dataclass(frozen=True)
class Paving:
    candidates: tuple[Poly, ...]
    root: PavingLeaf | PavingSplit
    lower: Fraction | None
    upper: Fraction
    transform: Transform | None = None

    def __post_init__(self) -> None:
        cands = tuple(_typed_poly(p, f"candidates[{i}]") for i, p in enumerate(self.candidates))
        object.__setattr__(self, "candidates", cands)
        if not isinstance(self.root, (PavingLeaf, PavingSplit)):
            raise CertificateError("paving root must be a PavingLeaf or PavingSplit")
        if self.transform is not None and not isinstance(self.transform, Transform):
            raise CertificateError("transform must be a Transform")
        try:
            upper = parse_rational(self.upper)
            lower = None if self.lower is None else parse_rational(self.lower)
        except RationalError as e:
            raise CertificateError(f"paving claim: {e}") from None
        if upper < 0 or (lower is not None and lower < 0):
            raise CertificateError("claim bounds must be nonnegative")
        object.__setattr__(self, "upper", upper)
        object.__setattr__(self, "lower", lower)
        # Same structural limits as the JSON path, plus candidate references.
        nodes = 0
        stack: list[tuple[PavingLeaf | PavingSplit, int]] = [(self.root, 0)]
        while stack:
            node, depth = stack.pop()
            nodes += 1
            if nodes > MAX_PAVING_NODES:
                raise CertificateError(f"paving has more than {MAX_PAVING_NODES} nodes")
            if depth > MAX_PAVING_DEPTH:
                raise CertificateError(f"paving is deeper than {MAX_PAVING_DEPTH}")
            if isinstance(node, PavingSplit):
                stack.append((node.left, depth + 1))
                stack.append((node.right, depth + 1))
            else:
                refs = ([] if node.p is None else [node.p]) + list(node.s or ()) + list(
                    node.corners or ()
                )
                for idx in refs:
                    if idx >= len(cands):
                        raise CertificateError(f"leaf candidate index {idx} is out of range")


@dataclass(frozen=True)
class Certificate:
    kind: str
    problem: Problem
    witnesses: tuple[Witness, ...] = ()
    gap: Fraction | None = None
    box: BoxClaim | None = None
    provenance: Mapping[str, Any] = field(default_factory=dict)
    paving: Paving | None = None

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise CertificateError(f"kind must be one of {KINDS}")
        if not isinstance(self.problem, Problem):
            raise CertificateError("problem must be a Problem")
        if not all(isinstance(w, Witness) for w in self.witnesses):
            raise CertificateError("witnesses must be Witness objects")
        object.__setattr__(self, "witnesses", tuple(self.witnesses))
        expected = {"witness": 1, "pair": 2}.get(self.kind, 0)
        if len(self.witnesses) != expected:
            raise CertificateError(f"kind {self.kind!r} needs exactly {expected} witness(es)")
        if self.kind == "pair":
            if self.gap is None:
                raise CertificateError("a pair certificate needs a gap")
            try:
                gap = parse_rational(self.gap)
            except RationalError as e:
                raise CertificateError(f"gap: {e}") from None
            if gap < 0:
                raise CertificateError("gap must be nonnegative")
            object.__setattr__(self, "gap", gap)
        elif self.gap is not None:
            raise CertificateError(f"kind {self.kind!r} takes no gap")
        if (self.kind == "box") != (self.box is not None):
            raise CertificateError("a box claim is required for kind 'box' and only there")
        if self.box is not None and not isinstance(self.box, BoxClaim):
            raise CertificateError("box must be a BoxClaim")
        if (self.kind == "paving") != (self.paving is not None):
            raise CertificateError("a paving is required for kind 'paving' and only there")
        if self.paving is not None and not isinstance(self.paving, Paving):
            raise CertificateError("paving must be a Paving")
        n = self.problem.num_params
        for i, w in enumerate(self.witnesses):
            if len(w.theta) != n:
                raise CertificateError(f"witnesses[{i}].theta must have {n} entries")
        if self.box is not None and (len(self.box.center) != n or len(self.box.half_width) != n):
            raise CertificateError(f"box center and half_width must have {n} entries")
        if self.box is not None and self.box.sensitivities and len(self.box.sensitivities) != n:
            raise CertificateError(f"box.sensitivities must have {n} entries")


# ---------------------------------------------------------------- parsing


def _require_mapping(obj: Any, where: str) -> Mapping[str, Any]:
    if not isinstance(obj, Mapping):
        raise CertificateError(f"{where} must be a JSON object")
    return obj


def _check_keys(obj: Mapping[str, Any], allowed: set[str], required: set[str], where: str) -> None:
    unknown = set(obj) - allowed
    if unknown:
        raise CertificateError(f"unknown key(s) in {where}: {sorted(unknown)}")
    missing = required - set(obj)
    if missing:
        raise CertificateError(f"missing key(s) in {where}: {sorted(missing)}")


def _rational_list(obj: Any, where: str, length: int | None = None) -> tuple[Fraction, ...]:
    if not isinstance(obj, list):
        raise CertificateError(f"{where} must be a JSON array")
    if length is not None and len(obj) != length:
        raise CertificateError(f"{where} must have {length} entries, got {len(obj)}")
    out = []
    for i, v in enumerate(obj):
        if not isinstance(v, str):
            raise CertificateError(f"{where}[{i}] must be a string rational, got {v!r}")
        try:
            out.append(parse_rational(v))
        except RationalError as e:
            raise CertificateError(f"{where}[{i}]: {e}") from None
    return tuple(out)


def _rational(obj: Any, where: str) -> Fraction:
    if not isinstance(obj, str):
        raise CertificateError(f"{where} must be a string rational, got {obj!r}")
    try:
        return parse_rational(obj)
    except RationalError as e:
        raise CertificateError(f"{where}: {e}") from None


def _poly(obj: Any, where: str) -> Poly:
    coeffs = _rational_list(obj, where)
    if len(coeffs) == 0:
        raise CertificateError(f"{where} must list at least one coefficient")
    if len(coeffs) - 1 > _MAX_DEGREE:
        raise CertificateError(f"{where} has degree above the limit {_MAX_DEGREE}")
    return Poly(coeffs)


def _model(obj: Any) -> Model:
    m = _require_mapping(obj, "problem.model")
    _check_keys(m, _MODEL_KEYS, _MODEL_KEYS - {"boundary"}, "problem.model")
    degree = m["coefficient_degree"]
    if isinstance(degree, bool) or not isinstance(degree, int):
        raise CertificateError("problem.model.coefficient_degree must be an integer")
    source = _poly(m["source"], "problem.model.source")
    terms_obj = m["nonlinearity"]
    if not isinstance(terms_obj, list):
        raise CertificateError("problem.model.nonlinearity must be a JSON array")
    terms = []
    for i, t in enumerate(terms_obj):
        where = f"problem.model.nonlinearity[{i}]"
        tm = _require_mapping(t, where)
        _check_keys(tm, _TERM_KEYS, _TERM_KEYS, where)
        power = tm["power"]
        if isinstance(power, bool) or not isinstance(power, int):
            raise CertificateError(f"{where}.power must be an integer")
        terms.append((power, _rational(tm["coefficient"], f"{where}.coefficient")))
    boundary = _rational_list(m.get("boundary", ["0", "0"]), "problem.model.boundary", 2)
    try:
        return Model(degree=degree, source=source, nonlinearity=tuple(terms),
                     boundary=(boundary[0], boundary[1]))
    except ProblemError as e:
        raise CertificateError(f"problem.model: {e}") from None


def _problem(obj: Any, version: int) -> Problem:
    m = _require_mapping(obj, "problem")
    if version == 1:
        _check_keys(m, _PROBLEM_KEYS, _PROBLEM_KEYS - {"target"}, "problem")
        model = V1_MODEL
    else:
        _check_keys(m, _PROBLEM_KEYS | {"model"}, (_PROBLEM_KEYS - {"target"}) | {"model"},
                    "problem")
        model = _model(m["model"])
    box_obj = m["box"]
    if not isinstance(box_obj, list) or len(box_obj) != model.num_params:
        raise CertificateError(
            f"problem.box must be an array of {model.num_params} [lo, hi] pairs"
        )
    box = tuple(_rational_list(iv, f"problem.box[{j}]", 2) for j, iv in enumerate(box_obj))
    target = m.get("target", 0)
    if isinstance(target, bool) or not isinstance(target, int):
        raise CertificateError("problem.target must be an integer")
    try:
        return Problem(
            sensors=_rational_list(m["sensors"], "problem.sensors"),
            data=_rational_list(m["data"], "problem.data"),
            epsilon=_rational(m["epsilon"], "problem.epsilon"),
            box=tuple((lo, hi) for lo, hi in box),
            target=target,
            model=model,
        )
    except ProblemError as e:
        raise CertificateError(f"problem: {e}") from None


def _list(m: Mapping[str, Any], key: str) -> list[Any]:
    v = m.get(key, [])
    if not isinstance(v, list):
        raise CertificateError(f"{key} must be a JSON array")
    return v


def _witness(obj: Any, where: str) -> Witness:
    m = _require_mapping(obj, where)
    _check_keys(m, _WITNESS_KEYS, _WITNESS_KEYS, where)
    return Witness(
        theta=_rational_list(m["theta"], f"{where}.theta"),
        p=_poly(m["p"], f"{where}.p"),
    )


def parse_certificate(obj: Any) -> Certificate:
    """Validate a decoded JSON object and return a typed Certificate.

    Raises CertificateError on any structural problem.
    """
    m = _require_mapping(obj, "certificate")
    if m.get("format") != FORMAT:
        raise CertificateError(f"format must be {FORMAT!r}")
    version = m.get("version")
    if type(version) is not int or version not in SUPPORTED_VERSIONS:
        raise CertificateError(
            f"unsupported version {version!r}; this checker reads {SUPPORTED_VERSIONS}"
        )
    kind = m.get("kind")
    if kind not in KINDS:
        raise CertificateError(f"kind must be one of {KINDS}, got {kind!r}")
    required = {"format", "version", "kind", "problem"}
    if kind == "witness":
        required |= {"witnesses"}
        allowed = required | {"provenance"}
    elif kind == "pair":
        required |= {"witnesses", "claim"}
        allowed = required | {"provenance"}
    elif kind == "box":
        required |= {"box", "claim"}
        allowed = required | {"provenance"}
    else:  # paving
        required |= {"candidates", "paving", "claim"}
        allowed = required | {"provenance", "transform"}
    _check_keys(m, allowed, required, "certificate")
    problem = _problem(m["problem"], version)
    provenance = m.get("provenance", {})
    if not isinstance(provenance, Mapping):
        raise CertificateError("provenance must be a JSON object")

    if kind in ("witness", "pair"):
        ws = m["witnesses"]
        expected = 1 if kind == "witness" else 2
        if not isinstance(ws, list) or len(ws) != expected:
            raise CertificateError(f"kind {kind!r} needs exactly {expected} witness(es)")
        witnesses = tuple(_witness(w, f"witnesses[{i}]") for i, w in enumerate(ws))
        gap = None
        if kind == "pair":
            claim = _require_mapping(m["claim"], "claim")
            _check_keys(claim, {"gap"}, {"gap"}, "claim")
            gap = _rational(claim["gap"], "claim.gap")
            if gap < 0:
                raise CertificateError("claim.gap must be nonnegative")
        return Certificate(kind, problem, witnesses, gap, None, provenance)

    if kind == "paving":
        paving = _paving(m["candidates"], m["paving"], m["claim"])
        if "transform" in m:
            paving = Paving(paving.candidates, paving.root, paving.lower, paving.upper,
                            _transform(m["transform"]))
        return Certificate(kind, problem, (), None, None, provenance, paving)

    b = _require_mapping(m["box"], "box")
    _check_keys(b, _BOX_KEYS, {"center", "half_width"}, "box")
    if ("p" in b) == ("corners" in b):
        raise CertificateError("box needs exactly one of 'p' and 'corners'")
    corners = None
    if "corners" in b:
        if "sensitivities" in b:
            raise CertificateError("a corners box takes no sensitivities")
        cs = b["corners"]
        if not isinstance(cs, list) or len(cs) != 2:
            raise CertificateError("box.corners must be [p_lower_corner, p_upper_corner]")
        corners = (_poly(cs[0], "box.corners[0]"), _poly(cs[1], "box.corners[1]"))
    claim = _require_mapping(m["claim"], "claim")
    _check_keys(claim, {"status"}, {"status"}, "claim")
    status = claim["status"]
    if status not in ("inside", "outside"):
        raise CertificateError("claim.status must be 'inside' or 'outside'")
    box = BoxClaim(
        center=_rational_list(b["center"], "box.center"),
        half_width=_rational_list(b["half_width"], "box.half_width"),
        p=_poly(b["p"], "box.p") if "p" in b else None,
        status=status,
        sensitivities=tuple(
            _poly(s, f"box.sensitivities[{i}]") for i, s in enumerate(_list(b, "sensitivities"))
        ),
        corners=corners,
    )
    if any(h < 0 for h in box.half_width):
        raise CertificateError("box.half_width entries must be nonnegative")
    return Certificate(kind, problem, (), None, box, provenance)


def _transform(obj: Any) -> Transform:
    t = _require_mapping(obj, "transform")
    _check_keys(t, {"origin", "matrix", "root"}, {"origin", "matrix", "root"}, "transform")
    origin = _rational_list(t["origin"], "transform.origin")
    if not isinstance(t["matrix"], list):
        raise CertificateError("transform.matrix must be an array of rows")
    matrix = tuple(_rational_list(r, f"transform.matrix[{i}]", len(origin))
                   for i, r in enumerate(t["matrix"]))
    if not isinstance(t["root"], list):
        raise CertificateError("transform.root must be an array of [lo, hi] pairs")
    root = tuple(_rational_list(iv, f"transform.root[{i}]", 2) for i, iv in enumerate(t["root"]))
    return Transform(origin, matrix, tuple((a, b) for a, b in root))


def _paving(cands_obj: Any, tree_obj: Any, claim_obj: Any) -> Paving:
    if not isinstance(cands_obj, list):
        raise CertificateError("candidates must be a JSON array")
    candidates = tuple(_poly(c, f"candidates[{i}]") for i, c in enumerate(cands_obj))
    claim = _require_mapping(claim_obj, "claim")
    _check_keys(claim, {"lower", "upper"}, {"upper"}, "claim")
    upper = _rational(claim["upper"], "claim.upper")
    lower = _rational(claim["lower"], "claim.lower") if "lower" in claim else None
    if upper < 0 or (lower is not None and lower < 0):
        raise CertificateError("claim bounds must be nonnegative")

    # Iterative post-order build: avoids recursion limits on deep trees.
    count = 0
    results: list[PavingLeaf | PavingSplit] = []
    stack: list[tuple[Any, int, str, bool]] = [(tree_obj, 0, "paving", False)]
    while stack:
        node, depth, where, expanded = stack.pop()
        if not expanded:
            count += 1
            if count > MAX_PAVING_NODES:
                raise CertificateError(f"paving has more than {MAX_PAVING_NODES} nodes")
            if depth > MAX_PAVING_DEPTH:
                raise CertificateError(f"paving is deeper than {MAX_PAVING_DEPTH}")
            m = _require_mapping(node, where)
            if "split" in m:
                _check_keys(m, {"split", "at", "children"}, {"split", "at", "children"}, where)
                axis, children = m["split"], m["children"]
                if isinstance(axis, bool) or not isinstance(axis, int):
                    raise CertificateError(f"{where}.split must be an integer axis")
                if not (0 <= axis <= MAX_COEFFICIENT_DEGREE):
                    raise CertificateError(
                        f"{where}.split must be in 0..{MAX_COEFFICIENT_DEGREE}"
                    )
                _rational(m["at"], f"{where}.at")
                if not isinstance(children, list) or len(children) != 2:
                    raise CertificateError(f"{where}.children must hold exactly two nodes")
                stack.append((node, depth, where, True))
                stack.append((children[1], depth + 1, f"{where}.children[1]", False))
                stack.append((children[0], depth + 1, f"{where}.children[0]", False))
                continue
            _check_keys(m, {"status", "p", "s", "corners"}, {"status"}, where)
            status = m["status"]
            if status not in _STATUSES:
                raise CertificateError(f"{where}.status must be one of {_STATUSES}")
            idx = m.get("p")
            if status == "unresolved":
                if "p" in m or "s" in m or "corners" in m:  # forbidden, even as null
                    raise CertificateError(f"{where}: an unresolved leaf takes no candidate")
            elif "corners" in m:
                if "p" in m or "s" in m:
                    raise CertificateError(f"{where}: a corners leaf takes no p or s")
                cs = m["corners"]
                if not isinstance(cs, list) or len(cs) != 2 or any(
                    isinstance(j, bool) or not isinstance(j, int) or not 0 <= j < len(candidates)
                    for j in cs
                ):
                    raise CertificateError(f"{where}.corners must be two valid candidate indices")
                results.append(PavingLeaf(status, None, None, (cs[0], cs[1])))
                continue
            elif status == "outside" and "p" not in m and "s" not in m:
                results.append(PavingLeaf(status, None))
                continue
            else:
                if isinstance(idx, bool) or not isinstance(idx, int):
                    raise CertificateError(f"{where}.p must be a candidate index")
                if not (0 <= idx < len(candidates)):
                    raise CertificateError(f"{where}.p = {idx} is out of range")
            sens = None
            if "s" in m:
                sens_obj = m["s"]
                if not isinstance(sens_obj, list):
                    raise CertificateError(f"{where}.s must be an array of candidate indices")
                for j in sens_obj:
                    if isinstance(j, bool) or not isinstance(j, int) or not (
                        0 <= j < len(candidates)
                    ):
                        raise CertificateError(f"{where}.s has an invalid index {j!r}")
                sens = tuple(sens_obj)
            results.append(PavingLeaf(status, idx, sens))
        else:
            # children were pushed right-then-left, so the left subtree finished first
            right = results.pop()
            left = results.pop()
            results.append(PavingSplit(node["split"], parse_rational(node["at"]), left, right))
    (root,) = results
    return Paving(candidates, root, lower, upper)


#: Resource budgets for decoding certificate JSON (see docs/known-limitations.md).
MAX_CERTIFICATE_BYTES = 64 * 1024 * 1024
MAX_JSON_DEPTH = 512   # deepest shipped paving nests 71 levels; well below recursion limits
MAX_JSON_INT_DIGITS = 4000


def _json_depth_ok(text: str, limit: int) -> bool:
    """Linear scan of bracket nesting outside strings, before any parsing."""
    depth, in_str, esc = 0, False, False
    for ch in text:
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
        elif ch == '"':
            in_str = True
        elif ch in "[{":
            depth += 1
            if depth > limit:
                return False
        elif ch in "]}":
            depth -= 1
    return True


def loads_certificate_json(text: str) -> Any:
    """Decode certificate JSON text under strict budgets.

    Rejected: JSON floats, NaN and Infinity; duplicate object keys (ambiguous
    certificates); integer literals longer than MAX_JSON_INT_DIGITS digits;
    nesting deeper than MAX_JSON_DEPTH; input larger than MAX_CERTIFICATE_BYTES.
    """
    if not isinstance(text, str):
        raise CertificateError("certificate text must be a string")
    if len(text.encode("utf-8")) > MAX_CERTIFICATE_BYTES:
        raise CertificateError(f"certificate larger than {MAX_CERTIFICATE_BYTES} bytes")
    if not _json_depth_ok(text, MAX_JSON_DEPTH):
        raise CertificateError(f"JSON nesting deeper than {MAX_JSON_DEPTH}")

    def no_floats(s: str) -> Any:
        raise CertificateError(f"JSON float {s[:40]} rejected: write rationals as strings")

    def bounded_int(s: str) -> int:
        if len(s.lstrip("-")) > MAX_JSON_INT_DIGITS:
            raise CertificateError("JSON integer literal too long")
        return int(s)

    def unique_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise CertificateError(f"duplicate JSON key {k[:40]!r}")
            out[k] = v
        return out

    try:
        return json.loads(text, parse_float=no_floats, parse_constant=no_floats,
                          parse_int=bounded_int, object_pairs_hook=unique_keys)
    except json.JSONDecodeError as e:
        raise CertificateError(f"invalid JSON: {e}") from None
    except RecursionError:
        raise CertificateError("JSON nesting too deep") from None


def read_certificate_json(path: str | Path) -> Any:
    """Decode a certificate file under the budgets of :func:`loads_certificate_json`."""
    p = Path(path)
    if p.stat().st_size > MAX_CERTIFICATE_BYTES:
        raise CertificateError(f"certificate larger than {MAX_CERTIFICATE_BYTES} bytes")
    try:
        with open(p, encoding="utf-8") as f:
            text = f.read()
    except UnicodeDecodeError as exc:
        raise CertificateError(f"certificate is not UTF-8 text: {exc}") from None
    return loads_certificate_json(text)


def load_certificate(path: str | Path) -> Certificate:
    """Read and parse a (1-D) certificate file. JSON numbers that are floats are rejected."""
    return parse_certificate(read_certificate_json(path))


# ----------------------------------------------------------- construction


def _fmt_list(values: Sequence[Fraction | int | str]) -> list[str]:
    return [format_rational(parse_rational(v)) for v in values]


def model_to_dict(model: Model) -> dict[str, Any]:
    return {
        "coefficient_degree": model.degree,
        "source": _fmt_list(model.source.coeffs or (Fraction(0),)),
        "nonlinearity": [
            {"power": m, "coefficient": format_rational(a)} for m, a in model.nonlinearity
        ],
        "boundary": _fmt_list(model.boundary),
    }


def problem_to_dict(problem: Problem) -> dict[str, Any]:
    return {
        "sensors": _fmt_list(problem.sensors),
        "data": _fmt_list(problem.data),
        "epsilon": format_rational(problem.epsilon),
        "box": [_fmt_list(iv) for iv in problem.box],
        "target": problem.target,
        "model": model_to_dict(problem.model),
    }


def witness_to_dict(theta: Sequence[Fraction | int | str], p: Poly) -> dict[str, Any]:
    coeffs = p.coeffs or (Fraction(0),)
    return {"theta": _fmt_list(theta), "p": _fmt_list(coeffs)}


def _envelope(kind: str, problem: Problem, provenance: Mapping[str, Any] | None) -> dict[str, Any]:
    d: dict[str, Any] = {
        "format": FORMAT,
        "version": VERSION,
        "kind": kind,
        "problem": problem_to_dict(problem),
    }
    if provenance:
        d["provenance"] = dict(provenance)
    return d


def make_witness_certificate(
    problem: Problem,
    theta: Sequence[Fraction],
    p: Poly,
    provenance: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    d = _envelope("witness", problem, provenance)
    d["witnesses"] = [witness_to_dict(theta, p)]
    return _reorder(d)


def make_pair_certificate(
    problem: Problem,
    w1: tuple[Sequence[Fraction], Poly],
    w2: tuple[Sequence[Fraction], Poly],
    gap: Fraction,
    provenance: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    d = _envelope("pair", problem, provenance)
    d["witnesses"] = [witness_to_dict(*w1), witness_to_dict(*w2)]
    d["claim"] = {"gap": format_rational(gap)}
    return _reorder(d)


def make_box_certificate(
    problem: Problem,
    center: Sequence[Fraction],
    half_width: Sequence[Fraction],
    p: Poly | None,
    status: str,
    provenance: Mapping[str, Any] | None = None,
    sensitivities: Sequence[Poly] | None = None,
    corners: tuple[Poly, Poly] | None = None,
) -> dict[str, Any]:
    """Box certificate with a single candidate ``p`` (optionally an affine family via
    ``sensitivities``) or, with ``p=None``, a monotone ``corners=(p_lo, p_hi)`` box."""
    d = _envelope("box", problem, provenance)
    d["box"] = {
        "center": _fmt_list(center),
        "half_width": _fmt_list(half_width),
    }
    if p is not None:
        d["box"]["p"] = _fmt_list(p.coeffs or (Fraction(0),))
    if corners is not None:
        d["box"]["corners"] = [_fmt_list(c.coeffs or (Fraction(0),)) for c in corners]
    if sensitivities:
        d["box"]["sensitivities"] = [_fmt_list(s.coeffs or (Fraction(0),)) for s in sensitivities]
    d["claim"] = {"status": status}
    return _reorder(d)


def make_paving_certificate(
    problem: Problem,
    candidates: Sequence[Poly],
    tree: Mapping[str, Any],
    upper: Fraction,
    lower: Fraction | None = None,
    provenance: Mapping[str, Any] | None = None,
    transform: tuple[Sequence[Fraction], Sequence[Sequence[Fraction]],
                     Sequence[Sequence[Fraction]]] | None = None,
) -> dict[str, Any]:
    """Build a paving certificate.

    ``tree`` uses the JSON node shape of DESIGN.md section 6; ``at`` values may be
    Fractions and are formatted here. ``transform=(origin, matrix, root)`` makes it
    oriented (THEORY Theorem 8): leaves are boxes in phi, theta = origin + matrix @ phi.
    """
    d = _envelope("paving", problem, provenance)
    d["candidates"] = [_fmt_list(p.coeffs or (Fraction(0),)) for p in candidates]
    d["paving"] = _format_tree(tree)
    claim: dict[str, str] = {}
    if lower is not None:
        claim["lower"] = format_rational(lower)
    claim["upper"] = format_rational(upper)
    d["claim"] = claim
    if transform is not None:
        origin, matrix, root = transform
        d["transform"] = {
            "origin": _fmt_list(origin),
            "matrix": [_fmt_list(row) for row in matrix],
            "root": [_fmt_list(iv) for iv in root],
        }
    return _reorder(d)


def _format_tree(tree: Mapping[str, Any]) -> dict[str, Any]:
    root: dict[str, Any] = {}
    stack: list[tuple[Mapping[str, Any], dict[str, Any]]] = [(tree, root)]
    while stack:
        src, dst = stack.pop()
        if "split" in src:
            dst["split"] = src["split"]
            dst["at"] = format_rational(parse_rational(src["at"]))
            kids: list[dict[str, Any]] = [{}, {}]
            dst["children"] = kids
            stack.append((src["children"][0], kids[0]))
            stack.append((src["children"][1], kids[1]))
        else:
            dst["status"] = src["status"]
            if src.get("p") is not None:
                dst["p"] = src["p"]
            if src.get("s") is not None:
                dst["s"] = list(src["s"])
            if src.get("corners") is not None:
                dst["corners"] = list(src["corners"])
    return root


_ORDER = [
    "format", "version", "kind", "problem", "witnesses", "box", "transform", "candidates",
    "paving", "claim", "provenance",
]


def _reorder(d: dict[str, Any]) -> dict[str, Any]:
    return {k: d[k] for k in _ORDER if k in d}


def dump_certificate(cert: Mapping[str, Any], path: str | Path) -> None:
    """Write a certificate dict as pretty JSON (validating it first)."""
    parse_certificate(cert)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(cert, f, indent=2)
        f.write("\n")
