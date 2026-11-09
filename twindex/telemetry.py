"""Untrusted run diagnostics. These numbers are never proof inputs."""
import json
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from time import perf_counter

from .rational import format_rational


def peak_rss_bytes():
    """Process lifetime high-water RSS, not incremental run memory; None if unavailable."""
    try:
        import resource
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return int(value if sys.platform == 'darwin' else value * 1024)
    except (ImportError, OSError, AttributeError):
        return None


class SearchTelemetry:
    def __init__(self, workflow):
        self.start = perf_counter()
        self.data = {'schema_version': 1, 'workflow': workflow, 'proof_input': False,
                     'times_seconds': {}, 'rejections': {}, 'history': [],
                     'lower': None, 'upper': None, 'termination_reason': 'running'}
        self.rejections = Counter()

    @contextmanager
    def stage(self, name):
        start = perf_counter()
        try:
            yield
        finally:
            times = self.data['times_seconds']
            times[name] = times.get(name, 0.0) + perf_counter() - start

    def reject(self, reason):
        self.rejections[str(reason)] += 1

    def finish(self, destination=None, **fields):
        self.data.update(fields)
        self.data.update(wall_seconds=perf_counter()-self.start,
                         peak_rss_bytes=peak_rss_bytes(),
                         rss_scope='process_lifetime_high_water',
                         rejections=dict(self.rejections))
        if destination is not None:
            if isinstance(destination, dict):
                destination.clear()
                destination.update(self.data)
            else:
                path = Path(destination)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(self.data, indent=2, allow_nan=False)+'\n',
                                encoding='utf-8')
        return self.data


def volume(box):
    from fractions import Fraction
    from math import prod
    return prod((hi-lo for lo, hi in box), start=Fraction(1))


def rational(value):
    return None if value is None else format_rational(value)
