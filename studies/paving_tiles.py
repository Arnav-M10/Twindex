"""Exact check that the parts of a split paving tile one box and state one problem.

The parts must agree in everything except the box, claim the same, lie in the hull of all
parts, have disjoint interiors, and their volumes must add up to that of the hull.

Run: python studies/paving_tiles.py part.json.gz [part.json.gz ...]
Prints a JSON summary with the SHA-256 of every part. The parts themselves are checked by
`twindex check` and by the second checker; this script only joins their conclusions.
"""
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path


def leaves(node, status):
    if 'status' in node:
        return node['status'] == status
    return sum(leaves(v, status) for v in node.values() if isinstance(v, dict)) + sum(
        leaves(v, status) for vs in node.values() if isinstance(vs, list)
        for v in vs if isinstance(v, dict))


def main():
    problems, claims, boxes, rows = [], [], [], []
    for name in sys.argv[1:]:
        raw = Path(name).read_bytes()
        cert = json.loads(gzip.decompress(raw))
        box = cert['problem'].pop('box')
        boxes.append([tuple(Fraction(v) for v in ab) for ab in box])
        problems.append(cert['problem'])
        claims.append(cert['claim'])
        rows.append({'file': Path(name).name, 'sha256': hashlib.sha256(raw).hexdigest(),
                     'kib': round(len(raw) / 1024), 'box': box,
                     'excluded': int(leaves(cert['paving'], 'outside')),
                     'unresolved': int(leaves(cert['paving'], 'unresolved'))})
    hull = [(min(b[j][0] for b in boxes), max(b[j][1] for b in boxes))
            for j in range(len(boxes[0]))]
    volume = [prod(hi - lo for lo, hi in b) for b in boxes]
    disjoint = all(any(p[1] <= q[0] or q[1] <= p[0] for p, q in zip(a, b, strict=True))
                   for a, b in combinations(boxes, 2))
    same = all(p == problems[0] for p in problems) and all(c == claims[0] for c in claims)
    tiles = disjoint and sum(volume) == prod(hi - lo for lo, hi in hull)
    print(json.dumps({'box': [[str(v) for v in ab] for ab in hull], 'claim': claims[0],
                      'same_problem_and_claim': same, 'parts_tile_the_box': tiles,
                      'excluded': sum(r['excluded'] for r in rows), 'parts': rows}, indent=1))
    sys.exit(not (same and tiles))


if __name__ == '__main__':
    main()
