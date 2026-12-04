"""Run a small explicit comparison-mutation campaign in disposable source copies.

These mutants exercise named proof obligations, not a claim of exhaustive mutation
coverage. Exit 1 on a survivor or test infrastructure error; never edit the checkout.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# (module, exact source anchor, replacement). Missing anchors fail closed.
MUTANTS = [
    ('checker', 'if dev + s > eps:', 'if dev + s >= eps:'),
    ('checker', 'if actual < gap_claim:', 'if actual > gap_claim:'),
    ('checker', 'if paving.upper < upper_cert:', 'if paving.upper > upper_cert:'),
    ('elliptic2d', 'if dev + s > problem.epsilon:', 'if dev + s >= problem.epsilon:'),
    ('parabolic', 'if dev + s > problem.epsilon:', 'if dev + s >= problem.epsilon:'),
    ('ode', 'if dev + ebound > eps_i:', 'if dev + ebound >= eps_i:'),
    ('ode', 'if gap < 0 or actual < gap:', 'if gap < 0 or actual > gap:'),
    ('ode_bounds', 'if abs(val-y) - error > problem.bound(i):',
     'if abs(val-y) - error >= problem.bound(i):'),
    ('ode_bounds', 'if upper < width:', 'if upper > width:'),
    ('forward', 'if gap < 0 or actual < gap:', 'if gap < 0 or actual > gap:'),
]


def run_tests(directory: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, '-m', 'pytest', '-q', '-x', 'tests/test_adversarial_corpus.py',
         'tests/test_forward.py'],
        cwd=directory, env={**os.environ, 'PYTHONPATH': str(directory),
                            'PYTHONDONTWRITEBYTECODE': '1'},
        capture_output=True, text=True, timeout=90,
    )


def main() -> int:
    with tempfile.TemporaryDirectory(prefix='twindex-mutants-') as tmp:
        work = Path(tmp)
        shutil.copytree(ROOT / 'twindex', work / 'twindex',
                        ignore=shutil.ignore_patterns('__pycache__'))
        (work / 'tests').mkdir()
        shutil.copy(ROOT / 'tests/test_adversarial_corpus.py', work / 'tests')
        # test_forward.py replays the shipped examples through twindex.forward.
        shutil.copy(ROOT / 'tests/test_forward.py', work / 'tests')
        shutil.copytree(ROOT / 'examples', work / 'examples',
                        ignore=shutil.ignore_patterns('__pycache__'))
        shutil.copytree(ROOT / 'tests/adversarial', work / 'tests/adversarial')
        baseline = run_tests(work)
        if baseline.returncode:
            print('Baseline failed:', baseline.stdout, baseline.stderr)
            return 1
        survivors = []
        for module, anchor, replacement in MUTANTS:
            path = work / 'twindex' / (module + '.py')
            source = path.read_text()
            if anchor not in source:
                print(f'Missing mutation anchor: {module}: {anchor}')
                return 1
            # Mutate every occurrence: both ordinary and oriented upper checks
            # implement the same named obligation.
            path.write_text(source.replace(anchor, replacement))
            try:
                result = run_tests(work)
            finally:
                path.write_text(source)
            if result.returncode == 1 and '1 failed' in result.stdout:
                print(f'KILLED {module}: {anchor}')
            elif result.returncode == 0:
                survivors.append((module, anchor))
                print(f'SURVIVED {module}: {anchor}')
            else:
                print('Test infrastructure failure:', result.stdout, result.stderr)
                return 1
        print(f'{len(MUTANTS) - len(survivors)}/{len(MUTANTS)} mutants killed')
        return int(bool(survivors))


if __name__ == '__main__':
    raise SystemExit(main())
