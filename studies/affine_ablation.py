"""What the parameter sensitivities buy: SIR leaves again with candidates independent of theta.

For every excluded leaf of the +-b paving, drop the sensitivities and try to exclude the leaf on
any day with a positive true margin, over meshes, weights and tube radii. Counts successes.

Run: PYTHONPATH=.:studies python studies/affine_ablation.py b [workers] [every n-th leaf]
"""
import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

import numpy as np
import sir_paving as sir
from paving_closed_form import leaves

from twindex.ode_bounds import check_box_ode

DELTAS = [Fraction(v) for v in ('1/300', '1/100', '3/100', '3/50', '3/25', '1/4')]


def constant(args):
    b, box = args
    centre = tuple(float(sum(ab) / 2) for ab in box)
    half = np.array([float(ab[1] - ab[0]) / 2 for ab in box])
    sol = sir.trajectory(centre)
    at = sol(np.arange(1, 14))
    miss = np.abs(at[1] - np.array(sir.DATA) / sir.PUPILS) * sir.PUPILS
    gap = miss - sir.PUPILS * (np.abs(at[[4, 5]]) * half[:, None]).sum(0) - float(b)
    pr = sir.problem(b)
    for day in np.flatnonzero(gap > 0)[:3] + 1:
        for per_day in (max(4, int(np.ceil(3 * centre[0]))), int(np.ceil(8 * centre[0]))):
            for weight in ('3/10', '3/4', '3/2'):
                for delta in DELTAS:
                    cand = sir.candidate(sol, int(day), per_day, delta,
                                         (Fraction(1), Fraction(weight)), 5, 2 ** 24).base
                    if check_box_ode(pr, box, cand, 2).verdict.value == 'VALID':
                        return True
    return False


def main():
    b = Fraction(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    cert = json.loads(gzip.decompress((sir.OUT / f'b{sys.argv[1]}.json.gz').read_bytes()))
    box = [[Fraction(v) for v in ab] for ab in cert['problem']['box']]
    todo = [(b, tuple(map(tuple, leaf))) for s, leaf in leaves(cert['paving'], box)
            if s == 'outside'][::step]
    with ProcessPoolExecutor(workers) as pool:
        done = list(pool.map(constant, todo, chunksize=2))
    if step == 1:
        (sir.OUT.parents[1] / 'affine_ablation.json').write_text(json.dumps(
            {'b': sys.argv[1], 'leaves': len(done), 'excluded_without': sum(done)}) + '\n')
    print(f'b = {sys.argv[1]}: {sum(done)} of {len(done)} leaves excluded without sensitivities')


if __name__ == '__main__':
    main()
