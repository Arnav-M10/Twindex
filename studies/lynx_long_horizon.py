"""Lynx-hare twins with stored frames (THEORY Theorem 16), and how far each tube method reaches.

1. Rebuilds the certified pair for the lynx death rate on 1900-1920 with frames.
2. For both twins and horizons of 20 to 200 years, finds the first rung of a (degree, digits)
   ladder at which both exact checkers prove the frame tube. There are no data after year 20:
   beyond it this certifies the solution, not a fit.
3. Tries the stored envelopes of Theorem 14 on horizons up to 60 years, with the floating-point
   generator of studies/envelope_twins.py (two settings, at most 120 s each). This shows how far
   that generator reaches, not a limit of Theorem 14 itself. An extra datum with a bound of
   10**9 at the last time makes the candidate reach it without changing the problem otherwise.

Run: PYTHONPATH=.:studies python studies/lynx_long_horizon.py [workers]
Writes studies/results/lynx_long_horizon.json and
studies/results/real_data_runs/lynx_hare_1900_1920/pair_frame.json.gz.
"""
import gzip
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from fractions import Fraction as F
from multiprocessing import Process, Queue
from pathlib import Path
from queue import Empty

from twindex.checker import check_certificate
from twindex.ode import ODEProblem, check_witness_ode, make_certificate_ode, parse_certificate_ode
from twindex.solver_frame import frame_candidate
from twindex_ref import check_certificate as ref_check

RESULTS = Path(__file__).resolve().parent / 'results'
RUN = RESULTS / 'real_data_runs/lynx_hare_1900_1920'
LADDER = ((8, 12), (10, 14), (12, 16), (14, 18), (16, 20))
HORIZONS = (20, 40, 100, 200)
ENVELOPE_HORIZONS = (20, 30, 40, 60)
LIMIT = 120                                            # seconds per envelope attempt
RADIUS = F(1, 10 ** 4)


def load():
    source = json.loads((RUN / 'pair_envelope.json').read_text())
    _, problem, twins, gap = parse_certificate_ode(source)
    return problem, [th for th, _ in twins], gap


def longer(problem, horizon):
    """The same problem with one more datum, at the horizon, that nothing can miss."""
    if horizon <= problem.horizon:
        return problem
    noise = [problem.bound(i) for i in range(len(problem.measurements))]
    return ODEProblem(problem.model, (*problem.measurements, (F(horizon), 'H', F(0))),
                      problem.epsilon, problem.box, problem.target, (*noise, F(10 ** 9)))


def frame_row(job):
    twin, horizon, first = job
    problem, thetas, _ = load()
    problem, theta = longer(problem, horizon), thetas[twin]
    row = {'method': 'frame', 'twin': twin, 'years': horizon, 'per_unit': 8}
    for degree, digits in LADDER[first:]:
        begin = time.time()
        cand = frame_candidate(problem, theta, per_unit=8, degree=degree, digits=digits,
                               radius=[RADIUS] * 2)
        cert = make_certificate_ode(problem, [(theta, cand)])
        made = time.time() - begin
        begin = time.time()
        report = check_certificate(cert)
        main = time.time() - begin
        begin = time.time()
        second = ref_check(cert)['verdict']
        row.update(degree=degree, digits=digits, main=report.verdict.value, second=second,
                   seconds_generate=round(made, 1), seconds_main=round(main, 1),
                   seconds_second=round(time.time() - begin, 1),
                   bytes_gzip=len(gzip.compress(json.dumps(cert, separators=(',', ':')).encode())))
        if report.verdict.value == second == 'VALID':
            row['proved_error'] = float(F(report.details['frame_share']) * RADIUS)
            break
    return row


def envelope_try(twin, horizon, per_unit, noise, queue):
    from envelope_twins import witness
    from order_search import Model
    problem, thetas, _ = load()
    problem, theta = longer(problem, horizon), thetas[twin]
    try:
        cand = witness(Model(problem), theta, per_unit, 8, noise)
        queue.put(check_witness_ode(problem, theta, cand).verdict.value)
    except Exception as err:                           # the float generator may give up
        queue.put(f'generator stopped: {err}'[:80])


def envelope_row(job):
    """Each attempt runs in its own process and is stopped after LIMIT seconds."""
    twin, horizon = job
    row = {'method': 'envelope', 'twin': twin, 'years': horizon}
    for per_unit, noise in ((16, 1e-10), (32, 1e-13)):
        begin = time.time()
        queue = Queue()
        worker = Process(target=envelope_try, args=(twin, horizon, per_unit, noise, queue))
        worker.start()
        try:
            verdict = queue.get(timeout=LIMIT)
        except Empty:
            verdict = f'no result in {LIMIT} s'
            worker.kill()
        worker.join()
        row.update(per_unit=per_unit, degree=8, start=noise, main=verdict,
                   seconds=round(time.time() - begin, 1))
        if verdict == 'VALID':
            break
    return row


def pair():
    problem, thetas, gap = load()
    cands = [frame_candidate(problem, th, per_unit=8, degree=10, digits=14, radius=[RADIUS] * 2)
             for th in thetas]
    cert = make_certificate_ode(problem, list(zip(thetas, cands, strict=True)), gap)
    text = json.dumps(cert, separators=(',', ':')) + '\n'
    with gzip.GzipFile(RUN / 'pair_frame.json.gz', 'wb', mtime=0) as out:
        out.write(text.encode())
    cert = json.loads(text)
    return {'main': check_certificate(cert).verdict.value, 'second': ref_check(cert)['verdict'],
            'gap': float(gap), 'bytes_gzip': (RUN / 'pair_frame.json.gz').stat().st_size}


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    frames = [(twin, h, {20: 0, 40: 0, 100: 1, 200: 2}[h]) for h in HORIZONS for twin in (0, 1)]
    envelopes = [(twin, h) for h in ENVELOPE_HORIZONS for twin in (0, 1)]
    out = {'pair': None, 'rows': []}
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(pair), *(pool.submit(frame_row, j) for j in frames)]
        with ThreadPoolExecutor(max(1, workers // 3)) as side:
            slow = list(side.map(envelope_row, envelopes))
        out['pair'] = jobs[0].result()
        out['rows'] = [j.result() for j in jobs[1:]] + slow
    (RESULTS / 'lynx_long_horizon.json').write_text(json.dumps(out, indent=1) + '\n')
    print(out['pair'])
    for row in out['rows']:
        print(row)


if __name__ == '__main__':
    main()
