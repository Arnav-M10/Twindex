"""How far one tube radius (no stored envelope) carries the 20-year twins.

For each certified twin of the 1900-1920 lynx-hare data, the data are cut after a given year and
the tube search runs with uniform meshes up to 1,024 segments, then graded ones up to 2,000.

Run: PYTHONPATH=. python studies/lynx_tube_limit.py
Writes studies/results/lynx_tube_limit.json.
"""
import json
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

from twindex.ode import parse_certificate_ode
from twindex.solver_ode import fit_witness_ode

RESULTS = Path(__file__).resolve().parent / 'results'
SOURCE = RESULTS / 'real_data_runs/lynx_hare_1900_1920/pair_envelope.json'


def attempt(job):
    twin, year = job
    _, problem, witnesses, _ = parse_certificate_ode(json.loads(SOURCE.read_text()))
    keep = [i for i, m in enumerate(problem.measurements) if m[0] <= year]
    problem = replace(problem, measurements=tuple(problem.measurements[i] for i in keep),
                      noise=problem.noise and tuple(problem.noise[i] for i in keep))
    start = time.perf_counter()
    candidate, report = fit_witness_ode(problem, witnesses[twin][0], max_segments=1024,
                                        adaptive_segments=2000)
    return {'twin': twin + 1, 'years': year, 'verdict': report.verdict.name,
            'segments': None if candidate is None else len(candidate.pieces),
            'reason': (list(report.reasons) or [''])[0], 'seconds':
            round(time.perf_counter() - start, 1)}


def main():
    jobs = [(twin, year) for year in (12, 13, 14, 15, 16, 17, 18, 20) for twin in (0, 1)]
    with ProcessPoolExecutor(9) as pool:
        rows = []
        for row in pool.map(attempt, jobs):
            print(row, flush=True)
            rows.append(row)
    (RESULTS / 'lynx_tube_limit.json').write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()
