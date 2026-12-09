"""Multistart re-check of the profile likelihood at each twin's target value.

profile_all.py computes the profile by continuation along a grid. A profile
that is too high at a twin's value would wrongly put the twin outside the
interval. Here the profile at every twin's value is re-optimised from the twin
itself plus 20 random starts in the box (sigma = b/2), and compared with the
value in profile_all.json.

Run: PYTHONPATH=. python studies/profile_recheck.py [case ...]
Writes studies/results/profile_recheck.json (one entry per finished case).
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import profile_all as P  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'studies/results/profile_recheck.json'


def main(names):
    saved = json.loads((ROOT / 'studies/results/profile_all.json').read_text())
    results = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, obj in P.cases():
        if names and name not in names:
            continue
        if name not in saved:
            continue
        problem, forward, y, b, box, log, twins = P.setup(obj)
        lik = P.Likelihood(forward, y, b, P.SIGMAS.get(name, 2), name in P.LOG10)
        k = problem.target
        zbox = [tuple(P.to_z([v], [lg])[0] for v in pair)
                for pair, lg in zip(box, log, strict=True)]
        rng = np.random.default_rng(1)
        rows = saved[name]['known']['twins']
        best = lik.nll(twins[0], False) - rows[0]['twin_delta']
        out = []
        for i, t in enumerate(twins):
            zk = P.to_z([t[k]], [log[k]])[0]
            starts = [P.to_z(t, log)] + [[rng.uniform(lo, hi) for lo, hi in zbox]
                                         for _ in range(20)]
            value, _ = P.fit(lik, zbox, log, starts, False, fixed=(k, zk))
            out.append({'twin_target': t[k], 'profile_delta_saved': rows[i]['profile_delta'],
                        'profile_delta_multistart': value - best})
            print(name, out[-1], flush=True)
        results[name] = out
        OUT.write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])
