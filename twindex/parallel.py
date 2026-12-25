"""Check a certificate with several processes.

The trusted checker still reads the certificate, checks that the boxes cover the whole
parameter box, and decides. Only the checks of single boxes, which do not depend on each
other, go to a pool of processes that run the same trusted function.
"""
from __future__ import annotations

import os
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from typing import Any

from .certificate import Certificate
from .checker import DEFAULT_DEPTH, Report, check_certificate

FEW = 8          # with fewer boxes, starting processes takes longer than it saves


def check_parallel(cert: Certificate | dict[str, Any], depth: int = DEFAULT_DEPTH,
                   workers: int | None = None) -> Report:
    """The verdict of ``check_certificate``, found by ``workers`` processes (default: all)."""
    count = workers or os.cpu_count() or 1
    if count < 1:
        raise ValueError("workers must be positive")

    def run(check: Callable[[Any], Report], jobs: Sequence[Any]) -> Iterable[Report]:
        if count == 1 or len(jobs) < FEW:
            return map(check, jobs)
        with ProcessPoolExecutor(min(count, len(jobs))) as pool:
            return list(pool.map(check, jobs, chunksize=max(1, len(jobs) // (16 * count))))
    return check_certificate(cert, depth, run)
