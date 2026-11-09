"""Public evidence types (untrusted adapters; certification requires exact replay).

Hashes identify canonical UTF-8 JSON (sorted keys, compact separators, no NaN).
CertifiedResult accepts only certificates, never numerical audit reports or cached
verdicts. It snapshots the input and replays it before publishing any bound.
"""
import json
from dataclasses import dataclass, field
from fractions import Fraction
from hashlib import sha256
from typing import Any, Literal, cast

from .checker import Report, Verdict, check_certificate
from .rational import format_rational, parse_rational


def canonical_certificate(certificate: dict[str, Any]) -> bytes:
    return json.dumps(certificate, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=True, allow_nan=False).encode('utf-8')


class _UnprovedCertificate(ValueError):
    def __init__(self, report: Report):
        super().__init__(f'certificate did not replay VALID: {report.code}')
        self.report = report


@dataclass(frozen=True, init=False)
class CertifiedResult:
    """A freshly verified certificate; L/U apply only to its precise problem.

    A witness has neither L nor U. A box exclusion has neither a global U nor
    an emptiness claim about the entire prior. A pair may have L=0. Paving U=0
    alone does not distinguish a singleton from an empty compatible set.
    """

    kind: str
    verdict: Literal[Verdict.VALID] = field(init=False, default=Verdict.VALID)
    lower: Fraction | None
    upper: Fraction | None
    sha256: str
    _canonical: bytes = field(repr=False)

    def __init__(self, certificate: dict[str, Any], *, depth: int = 6):
        if not isinstance(certificate, dict):
            raise TypeError('CertifiedResult requires a certificate dictionary')
        snapshot = canonical_certificate(certificate)
        cert = json.loads(snapshot)
        replay = check_certificate(cert, depth)
        if replay.verdict is not Verdict.VALID:
            raise _UnprovedCertificate(replay)
        kind = cert['kind']
        claim = cert.get('claim', {})
        lower = (parse_rational(claim['gap']) if kind.startswith('pair') else
                 parse_rational(claim['lower']) if kind == 'paving' and 'lower' in claim else None)
        upper = (parse_rational(claim['upper']) if kind in ('paving', 'paving_ode') else None)
        for name, value in (('kind', kind), ('lower', lower), ('upper', upper),
                            ('sha256', sha256(snapshot).hexdigest()), ('_canonical', snapshot)):
            object.__setattr__(self, name, value)

    @property
    def certificate(self) -> dict[str, Any]:
        """Return a new copy, so mutation cannot change the verified snapshot."""
        return cast(dict[str, Any], json.loads(self._canonical))

    def to_dict(self) -> dict[str, Any]:
        return {'evidence': 'certified', 'kind': self.kind, 'verdict': self.verdict.value,
                'lower': None if self.lower is None else format_rational(self.lower),
                'upper': None if self.upper is None else format_rational(self.upper),
                'certificate': self.certificate, 'sha256': self.sha256}


@dataclass(frozen=True)
class NumericalEvidence:
    """Numerical output with a label callers cannot override in the constructor."""

    data: dict[str, Any]
    evidence: Literal['numerical_only'] = field(init=False, default='numerical_only')

    def to_dict(self) -> dict[str, Any]:
        return {'data': self.data, 'evidence': self.evidence}


@dataclass(frozen=True)
class Inconclusive:
    """No certified result; verdict preserves INVALID versus INCONCLUSIVE.

    INVALID describes the attempted certificate, never the entire prior unless
    a separate VALID exclusion proves that claim.
    """

    code: str
    reasons: tuple[str, ...]
    verdict: Verdict = Verdict.INCONCLUSIVE

    def __post_init__(self) -> None:
        if self.verdict is Verdict.VALID:
            raise ValueError('a VALID result requires CertifiedResult')

    def to_dict(self) -> dict[str, Any]:
        return {'evidence': 'unproved', 'code': self.code,
                'reasons': list(self.reasons), 'verdict': self.verdict.value}


def typed_certificate(certificate: dict[str, Any] | None, report: Report | None = None,
                      *, depth: int = 6) -> CertifiedResult | Inconclusive:
    """Replay available certificates; never promote a cached workflow verdict."""
    if certificate is not None:
        try:
            return CertifiedResult(certificate, depth=depth)
        except _UnprovedCertificate as error:
            replay = error.report
    else:
        replay = report or Report(Verdict.INCONCLUSIVE, ('No candidate certificate generated.',))
        if replay.verdict is Verdict.VALID:
            replay = Report(Verdict.INCONCLUSIVE, ('No certificate available for replay.',))
    return Inconclusive(replay.code, replay.reasons, replay.verdict)
