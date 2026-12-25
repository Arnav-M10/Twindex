"""Read certificate files, including gzip-compressed ones (untrusted convenience).

Decompression only turns bytes into text; the trusted decoder
(:func:`twindex.certificate.loads_certificate_json`) and checker then treat that
text exactly as they treat an uncompressed file. Keeping gzip here keeps it out
of the trusted core. The size budget applies to the decompressed text, so a
small compressed file cannot expand past it.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

from . import certificate
from .certificate import CertificateError, loads_certificate_json, read_certificate_json

__all__ = ["read_certificate_file", "write_certificate_file"]


def read_certificate_file(path: str | Path, max_bytes: int | None = None) -> Any:
    """Decode a certificate from ``.json`` or gzip-compressed ``.json.gz``.

    ``max_bytes`` replaces the size budget, which protects against hostile files. It has
    no effect on what a verdict means.
    """
    if max_bytes is not None:
        usual = certificate.MAX_CERTIFICATE_BYTES
        certificate.MAX_CERTIFICATE_BYTES = max_bytes
        try:
            return read_certificate_file(path)
        finally:
            certificate.MAX_CERTIFICATE_BYTES = usual
    p = Path(path)
    with open(p, "rb") as f:
        gzipped = f.read(2) == b"\x1f\x8b"
    if not gzipped:
        return read_certificate_json(p)
    limit = certificate.MAX_CERTIFICATE_BYTES
    try:
        with gzip.open(p, "rb") as f:
            raw = f.read(limit + 1)
    except (OSError, EOFError) as error:          # BadGzipFile is an OSError
        raise CertificateError(f"corrupt gzip certificate: {error}") from error
    if len(raw) > limit:
        raise CertificateError(f"certificate larger than {limit} bytes")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise CertificateError("certificate is not UTF-8 text") from error
    return loads_certificate_json(text)


def write_certificate_file(cert: dict[str, Any], path: str | Path) -> int:
    """Write a certificate as compact JSON, gzip-compressed if the name ends in ``.gz``.

    Returns the size of the JSON text in bytes.
    """
    raw = json.dumps(cert, separators=(",", ":")).encode()
    p = Path(path)
    p.write_bytes(gzip.compress(raw, 9, mtime=0) if p.suffix == ".gz" else raw + b"\n")
    return len(raw)
