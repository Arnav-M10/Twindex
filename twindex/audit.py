"""Untrusted measured-data workflow; only exact replay accepts evidence."""
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval

from .candidate import to_candidate
from .certificate import dump_certificate, make_witness_certificate
from .checker import Verdict, check_certificate, check_witness
from .model import Problem
from .poly import Poly
from .rational import format_rational, parse_rational
from .search import find_pair
from .solver import solve_bvp


def read_data(path):
    """Read exact x,y columns without a floating-point round trip."""
    with open(path, newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        if (reader.fieldnames is None or len(reader.fieldnames) != 2
                or set(reader.fieldnames) != {'x', 'y'}):
            raise ValueError('CSV must have exactly the columns x,y')
        rows = list(reader)
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError('CSV must contain complete x,y rows')
    return tuple(parse_rational(row['x']) for row in rows), tuple(
        parse_rational(row['y']) for row in rows)


def fit_seed(problem, *, n=32, iterations=30):
    """Bounded damped least squares, a heuristic with no feasibility guarantee."""
    lo, hi = np.array(problem.box, dtype=float).T
    theta = (lo + hi) / 2
    xs, y = np.array(problem.sensors, dtype=float), np.array(problem.data, dtype=float)

    def values(t):
        return chebval(2 * xs - 1, solve_bvp(t, n=n, model=problem.model))

    for _ in range(iterations):
        base = values(theta)
        error = base - y
        if np.max(np.abs(error)) < float(problem.epsilon) / 2:
            break
        jac = np.zeros((len(xs), len(theta)))
        for j in range(len(theta)):
            if hi[j] == lo[j]:
                continue
            probe = theta.copy()
            h = max(1e-4, abs(theta[j]) * 1e-4)
            probe[j] = min(hi[j], theta[j] + h)
            if probe[j] == theta[j]:
                probe[j] = max(lo[j], theta[j] - h)
            jac[:, j] = (values(probe) - base) / (probe[j] - theta[j])
        step = np.linalg.lstsq(jac, -error, rcond=None)[0]
        for backtrack in range(20):
            trial = np.clip(theta + 2.0**(-backtrack) * step, lo, hi)
            if np.linalg.norm(values(trial) - y) < np.linalg.norm(error):
                theta = trial
                break
        else:
            break
    return tuple(Fraction(f'{v:.12f}') for v in theta)


def audit(problem: Problem, output, *, estimate=None, n=32, rounds=3, depth=6):
    """Return an honest summary and paths; never infer uniqueness from failure."""
    seed = None
    # An estimate is accepted only after an exact check. If it fails, try a fit.
    attempts = [estimate, None] if estimate is not None else [None]
    for attempt in attempts:
        try:
            theta = (tuple(parse_rational(v) for v in attempt) if attempt is not None
                     else fit_seed(problem, n=n))
            p = Poly(to_candidate(
                solve_bvp(theta, n=n, model=problem.model), boundary=problem.model.boundary
            ))
            if check_witness(problem, theta, p, depth).verdict is Verdict.VALID:
                seed = (theta, p)
                break
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError):
            continue
    if seed is None:
        return 2, 'No compatible seed certified; recoverability remains undecided.'
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    witness = make_witness_certificate(problem, *seed)
    if check_certificate(witness, depth).verdict is not Verdict.VALID:
        raise RuntimeError('seed certificate failed replay')
    witness_path = output / 'seed.json'
    dump_certificate(witness, witness_path)
    try:
        pair = find_pair(problem, seed=seed[0], n=n, rounds=rounds, depth=depth)
    except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError):
        return 2, (f'Compatible seed certified: {witness_path}. No positive pair gap certified; '
                   'recoverability remains undecided.')
    pair_path = output / 'pair.json'
    dump_certificate(pair, pair_path)
    radius = format_rational(parse_rational(pair['claim']['gap']) / 2)
    return 0, (f'theta_{problem.target} cannot have a uniform absolute-error guarantee '
               f'better than +/-{radius} from these data (certified). '
               f'Certificates: {witness_path}, {pair_path}. '
               'This is a lower bound on worst-case uncertainty, not an upper bound.')
