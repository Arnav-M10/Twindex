"""Shared scientific-problem objects for every backend (trusted core).

A backend-independent view of what is being inferred: observations with their
noise bounds, the parameter prior, the target coordinate, and proof goals. Each
certified backend translates its own problem into these objects. The shared
verifier in :mod:`twindex.forward` decides witness and pair claims from them,
so the compatibility rules are written once rather than once per backend.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from fractions import Fraction

from .rational import parse_rational

__all__ = ["Observation", "Enclosure", "ProofGoal", "SharedProblem"]


class ProofGoal(Enum):
    WITNESS = "witness"   # one parameter value is compatible with every observation
    PAIR = "pair"         # two compatible values differ by at least a gap in the target


@dataclass(frozen=True)
class Observation:
    """Measured value ``value`` of observation ``id``, trusted to within ``bound``."""

    id: str
    value: Fraction
    bound: Fraction

    def __post_init__(self) -> None:
        object.__setattr__(self, "value", parse_rational(self.value))
        object.__setattr__(self, "bound", parse_rational(self.bound))
        if not isinstance(self.id, str) or not self.id:
            raise ValueError("observation id must be a nonempty string")
        if not self.bound > 0:
            raise ValueError("observation bound must be positive")


@dataclass(frozen=True)
class Enclosure:
    """A proved statement: the model's prediction for ``id`` lies in center +- radius."""

    id: str
    center: Fraction
    radius: Fraction

    def __post_init__(self) -> None:
        object.__setattr__(self, "center", parse_rational(self.center))
        object.__setattr__(self, "radius", parse_rational(self.radius))
        if self.radius < 0:
            raise ValueError("enclosure radius must be nonnegative")


@dataclass(frozen=True)
class SharedProblem:
    """Observations, prior box and target coordinate, independent of the backend."""

    observations: tuple[Observation, ...]
    prior: tuple[tuple[Fraction, Fraction], ...]
    target: int

    def __post_init__(self) -> None:
        ids = [o.id for o in self.observations]
        if not ids or len(set(ids)) != len(ids):
            raise ValueError("need at least one observation and distinct ids")
        prior = tuple((parse_rational(a), parse_rational(b)) for a, b in self.prior)
        if any(lo > hi for lo, hi in prior):
            raise ValueError("prior intervals need lo <= hi")
        if (isinstance(self.target, bool) or not isinstance(self.target, int)
                or not 0 <= self.target < len(prior)):
            raise ValueError("target must be an int index into the prior")
        object.__setattr__(self, "prior", prior)

    def contains(self, theta: tuple[Fraction, ...]) -> bool:
        return len(theta) == len(self.prior) and all(
            lo <= v <= hi for v, (lo, hi) in zip(theta, self.prior, strict=True))
