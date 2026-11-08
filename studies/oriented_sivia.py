"""Untrusted SVD-oriented SIVIA; all exclusions are replayed by the exact checker.

Run: PYTHONPATH=. python studies/oriented_sivia.py --leaves 1024
Numerical failures retain unresolved leaves. Numerical vertex sampling only screens
expensive exact checks; it never authorizes a classified leaf.
"""

import argparse
import heapq
import itertools
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as ch

from twindex.affine import ExpansionTooLarge, affine_residual_bound
from twindex.candidate import to_candidate
from twindex.certificate import dump_certificate, load_certificate, make_paving_certificate
from twindex.checker import Verdict, _sensor_analysis, check_certificate
from twindex.linalg import exact_inverse, interval_image
from twindex.poly import Poly
from twindex.solver import _f, _q, _source, solve_bvp

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / 'studies/results/phase/d3_m17_eps100000_pair.json'


def coordinates(problem, origin=None):
    """Numerical whitening, followed by exact inversion and exact prior coverage."""
    n = problem.num_params
    origin = tuple((a + b) / 2 for a, b in problem.box) if origin is None else tuple(origin)
    c = np.array(origin, dtype=float)
    xs = np.array(problem.sensors, dtype=float)
    jac = []
    for j in range(n):
        plus_theta, minus_theta = c.copy(), c.copy()
        plus_theta[j] += 0.1
        minus_theta[j] = max(0.0, c[j] - 0.1)
        plus = solve_bvp(plus_theta, n=32, model=problem.model)
        minus = solve_bvp(minus_theta, n=32, model=problem.model)
        jac.append(ch.chebval(2 * xs - 1, (plus - minus)
                              / (plus_theta[j] - minus_theta[j])))
    _, singular, vt = np.linalg.svd(np.array(jac).T / float(problem.epsilon), full_matrices=True)
    # Unobserved directions retain prior-scale units; exact invertibility is checked below.
    scales = np.ones(n) / max(float(max(b - a for a, b in problem.box)), 1.0)
    scales[:len(singular)] = np.maximum(singular, scales[:len(singular)])
    a = vt.T / scales
    matrix = tuple(tuple(F(round(float(v) * 2**24), 2**24) for v in row) for row in a)
    inverse = exact_inverse(matrix)
    shifted = tuple((lo - o, hi - o) for (lo, hi), o in zip(problem.box, origin, strict=True))
    root = interval_image((F(0),) * n, inverse, shifted)
    return origin, matrix, root, singular.tolist()


class Engine:
    def __init__(self, problem, transform, depth=4):
        self.problem, self.transform, self.depth = problem, transform, depth
        self.origin, self.matrix, self.root = transform
        self.a = np.array(self.matrix, dtype=float)
        self.n = problem.num_params
        self.directions = tuple(sum((problem.model.basis[j].scale(self.matrix[j][k])
                                     for j in range(self.n)), Poly()) for k in range(self.n))
        self.candidates, self.indices = [], {}
        self.attempts = self.failures = self.exact_checks = 0
        self.x = np.linspace(0, 1, 65)
        self.xs = np.array(problem.sensors, dtype=float)
        self.y = np.array(problem.data, dtype=float)

    def register(self, p):
        if p.coeffs not in self.indices:
            self.indices[p.coeffs] = len(self.candidates)
            self.candidates.append(p)
        return self.indices[p.coeffs]

    def hull(self, box):
        return interval_image(self.origin, self.matrix, box)

    def classify(self, box):
        hull = self.hull(box)
        if any(hi < a or lo > b for (lo, hi), (a, b) in
               zip(hull, self.problem.box, strict=True)):
            return {'status': 'outside'}
        self.attempts += 1
        try:
            return self._classify(box, hull)
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError,
                ExpansionTooLarge):
            self.failures += 1
            return {'status': 'unresolved'}

    def _classify(self, box, hull):
        center_phi = tuple((a + b) / 2 for a, b in box)
        half = tuple((b - a) / 2 for a, b in box)
        center = tuple(o + sum((v * c for v, c in zip(row, center_phi, strict=True)), F(0))
                       for o, row in zip(self.origin, self.matrix, strict=True))
        # The solver requires nonnegative theta. Extrapolate a family from a
        # clipped reference when the parallelotope centre is outside the prior.
        ref = np.maximum(np.array(center, dtype=float), 0.1)
        model = self.problem.model
        coeff = solve_bvp(ref, n=32, model=model)
        partials = []
        for j in range(self.n):
            step = np.zeros(self.n)
            step[j] = 0.05
            partials.append((solve_bvp(ref + step, n=32, model=model)
                             - solve_bvp(ref - step, n=32, model=model)) / 0.1)
        directional = self.a.T @ np.array(partials)
        coeff = coeff + (np.array(center, dtype=float) - ref) @ np.array(partials)
        # Screen using a sampled residual at vertices. This may underestimate
        # the true residual; the exact expansion below makes every decision.
        rho_sample = 0.0
        for signs in itertools.product((-1, 1), repeat=self.n):
            delta = np.array(half, dtype=float) * signs
            p = coeff + delta @ directional
            theta = np.array(center, dtype=float) + self.a @ delta
            r = (-ch.chebval(2*self.x-1, ch.chebder(p, 2, scl=2))
                 + _q(theta, self.x, model)*_f(ch.chebval(2*self.x-1, p), model)
                 - _source(self.x, model))
            rho_sample = max(rho_sample, float(np.max(np.abs(r))))
        vals = ch.chebval(2*self.xs-1, coeff)
        spread = np.array(half, dtype=float) @ np.abs(
            np.array([ch.chebval(2*self.xs-1, s) for s in directional]))
        error = spread + rho_sample*self.xs*(1-self.xs)/2
        eps = float(self.problem.epsilon)
        outside = np.any(np.abs(vals-self.y)-error > eps)
        inside = np.all(np.abs(vals-self.y)+error <= eps)
        in_prior = all(a <= lo <= hi <= b for (lo, hi), (a, b) in
                       zip(hull, self.problem.box, strict=True))
        if not outside and not (inside and in_prior):
            return {'status': 'unresolved'}
        p0 = Poly(to_candidate(coeff, degree=14, boundary=model.boundary))
        sens = tuple(Poly(to_candidate(s, degree=14)) for s in directional)
        self.exact_checks += 1
        rho = affine_residual_bound(model, center, half, p0, sens, self.depth,
                                    directions=self.directions)
        all_inside, is_outside, _ = _sensor_analysis(self.problem, p0, rho, sens, half)
        status = 'outside' if is_outside else 'inside' if all_inside and in_prior else 'unresolved'
        if status == 'unresolved':
            return {'status': status}
        return {'status': status, 'p': self.register(p0),
                's': [self.register(s) for s in sens]}


def run(problem, max_leaves=128, depth=4, transform=None, split_metric='sensor'):
    if not 1 <= max_leaves <= 100000:
        raise ValueError('max_leaves must be in 1..100000')
    if split_metric not in ('sensor', 'parameter'):
        raise ValueError('split_metric must be sensor or parameter')
    if transform is None:
        origin, matrix, root, _ = coordinates(problem)
        transform = origin, matrix, root
    engine = Engine(problem, transform, depth)
    weights = ([F(1)] * problem.num_params if split_metric == 'sensor' else
               [max(abs(row[j]) for row in transform[1]) for j in range(problem.num_params)])
    tree = {}
    pending, heaps = {}, ([], [])
    counter = 0
    final = []

    def push(node, box, level):
        nonlocal counter
        counter += 1
        pending[counter] = node, box, level
        lo, hi = engine.hull(box)[problem.target]
        plo, phi = problem.box[problem.target]
        heapq.heappush(heaps[0], (max(lo, plo), counter))
        heapq.heappush(heaps[1], (-min(hi, phi), counter))

    push(tree, transform[2], 0)
    turn = 0
    leaves = 1
    while pending:
        heap = heaps[turn % 2]
        turn += 1
        while heap and heap[0][1] not in pending:
            heapq.heappop(heap)
        if not heap:
            continue
        _, key = heapq.heappop(heap)
        node, box, level = pending.pop(key)
        decision = engine.classify(box)
        if decision['status'] != 'unresolved' or leaves >= max_leaves or level >= 190:
            node.update(decision)
            final.append((decision['status'], box))
            continue
        widths = [hi-lo for lo, hi in box]
        # Sensor scaling follows the local data geometry; parameter scaling
        # reduces wide extrapolation boxes and their nonlinear remainder.
        axis = max(range(problem.num_params), key=lambda j: widths[j]*weights[j])
        if widths[axis] == 0:
            node.update(status='unresolved')
            final.append(('unresolved', box))
            continue
        mid = sum(box[axis])/2
        left, right = {}, {}
        node.update(split=axis, at=mid, children=[left, right])
        for child, interval in ((left, (box[axis][0], mid)), (right, (mid, box[axis][1]))):
            child_box = tuple(interval if j == axis else iv for j, iv in enumerate(box))
            push(child, child_box, level+1)
        leaves += 1
    extents = []
    for status, box in final:
        if status == 'outside':
            continue
        hull = engine.hull(box)
        if any(hi < a or lo > b for (lo, hi), (a, b) in
               zip(hull, problem.box, strict=True)):
            continue
        lo, hi = hull[problem.target]
        a, b = problem.box[problem.target]
        extents.append((max(lo, a), min(hi, b)))
    upper = max(b for a, b in extents)-min(a for a, b in extents) if extents else F(0)
    return make_paving_certificate(problem, engine.candidates, tree, upper,
                                   transform=transform,
                                   provenance={'generator': 'studies/oriented_sivia.py'}), engine


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--leaves', type=int, default=128)
    parser.add_argument('--depth', type=int, default=4)
    parser.add_argument('--split-metric', choices=('sensor', 'parameter'), default='sensor')
    parser.add_argument('--problem', type=Path, default=DEFAULT)
    parser.add_argument('--output', type=Path, default=ROOT / 'studies/results/oriented')
    args = parser.parse_args()
    problem = load_certificate(args.problem).problem
    start = time.monotonic()
    cert, engine = run(problem, args.leaves, args.depth, split_metric=args.split_metric)
    generation = time.monotonic()-start
    print(f'Generated in {generation:.1f}s; replaying {len(engine.candidates)} candidates',
          flush=True)
    start = time.monotonic()
    report = check_certificate(cert, engine.depth)
    replay = time.monotonic()-start
    args.output.mkdir(parents=True, exist_ok=True)
    name = f'{args.problem.stem}_oriented_{args.leaves}'
    if args.split_metric != 'sensor':
        name += f'_{args.split_metric}'
    problem_path = args.problem.resolve()
    summary = dict(problem=str(problem_path.relative_to(ROOT))
                   if problem_path.is_relative_to(ROOT) else str(args.problem),
                   max_leaves=args.leaves,
                   verdict=report.verdict.value, details=report.details,
                   upper_float=float(F(cert['claim']['upper'])),
                   generation_seconds=generation, replay_seconds=replay,
                   attempts=engine.attempts, failures=engine.failures,
                   exact_checks=engine.exact_checks, candidates=len(engine.candidates),
                   checker_depth=engine.depth)
    summary['split_metric'] = args.split_metric
    if report.verdict is Verdict.VALID:
        dump_certificate(cert, args.output / f'{name}.json')
    (args.output / f'{name}.summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2), flush=True)
    if report.verdict is not Verdict.VALID:
        raise SystemExit(str(report.reasons))


if __name__ == '__main__':
    main()
