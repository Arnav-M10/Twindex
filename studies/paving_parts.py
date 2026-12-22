"""Check a large ODE paving leaf by leaf with both exact checkers, repair and split it.

A leaf that the second checker leaves undecided is searched again until both accept it (it
may be bisected). With parts > 1 the tree is cut near the root into that many or a few more
pavings of sub-boxes, each a certificate of its own; together they tile the original box.

Run: PYTHONPATH=.:studies python studies/paving_parts.py source workers parts file.json.gz [order]
source is a model of flu_models.py with its bound, such as sat:20, or theophylline:b.
Rewrites the file, or writes <file>_part<k>.json.gz, and prints a JSON summary.
"""
import gzip
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import flu_models
import theophylline_order
from order_search import load, settle

from twindex.checker import check_certificate
from twindex_ref import check_certificate as ref_check

GRIDS = (2, 8, 32)


def source(text):
    name, b = text.split(':')
    if name == 'theophylline':
        return (theophylline_order.problem, (b,)), theophylline_order.options()
    return (flu_models.problem, (name, Fraction(b))), flu_models.options()


def verdicts(problem, box, candidate):
    """(main checker accepts, cells per segment at which the second accepts or 0)."""
    cert = {'format': 'twindex-certificate', 'version': 2, 'kind': 'box_ode', 'problem': problem,
            'box': [[str(v) for v in ab] for ab in box], 'candidate': candidate,
            'claim': {'status': 'outside'}}
    main = check_certificate(cert).verdict.value == 'VALID'
    return main, next((g for g in GRIDS if ref_check(cert, g)['verdict'] == 'VALID'), 0)


def confirm(job):
    """The subtree for one leaf, accepted by both checkers: (tree, candidates, repaired)."""
    src, options, order, problem, box, candidate = job
    if candidate is not None and all(verdicts(problem, box, candidate)):
        return {'status': 'outside', 'candidate': 0}, [candidate], False
    found, axis = settle((src, order, box, options))
    if isinstance(found, dict) and found != candidate and all(verdicts(problem, box, found)):
        return {'status': 'outside', 'candidate': 0}, [found], True
    if axis is None:                                   # relatively widest side
        full = load(*src).problem.box
        axis = max(range(len(box)), key=lambda j: (box[j][1] - box[j][0])
                   / (full[j][1] - full[j][0]))
    mid, kids, cands = sum(box[axis]) / 2, [], []
    for side in ((box[axis][0], mid), (mid, box[axis][1])):
        half = tuple(side if j == axis else ab for j, ab in enumerate(box))
        tree, more, _ = confirm((src, options, order, problem, half, None))
        kids.append(shift(tree, len(cands)))
        cands += more
    return {'split': axis, 'at': str(mid), 'children': kids}, cands, True


def shift(node, by):
    if 'split' in node:
        return {**node, 'children': [shift(k, by) for k in node['children']]}
    return {**node, 'candidate': node['candidate'] + by} if 'candidate' in node else node


def walk(node, box, path=()):
    if 'split' not in node:
        yield path, node, box
        return
    j, at = node['split'], Fraction(node['at'])
    for k, side in enumerate(((box[j][0], at), (at, box[j][1]))):
        yield from walk(node['children'][k],
                        tuple(side if i == j else ab for i, ab in enumerate(box)), (*path, k))


def size(node):
    return sum(map(size, node['children'])) if 'split' in node else 1


def cut(node, box, parts):
    """At least parts subtrees that tile the box, by splitting the largest repeatedly."""
    pieces = [(node, box)]
    while len(pieces) < parts:
        k = max(range(len(pieces)), key=lambda i: size(pieces[i][0]))
        node, box = pieces.pop(k)
        j, at = node['split'], Fraction(node['at'])
        for kid, side in zip(node['children'], ((box[j][0], at), (at, box[j][1])), strict=True):
            pieces.append((kid, tuple(side if i == j else ab for i, ab in enumerate(box))))
    return pieces


def gather(node, old, new):
    """The subtree with its candidates renumbered into new."""
    if 'split' in node:
        return {**node, 'children': [gather(k, old, new) for k in node['children']]}
    if 'candidate' not in node:
        return node
    new.append(old[node['candidate']])
    return {**node, 'candidate': len(new) - 1}


def main():
    src, options = source(sys.argv[1])
    workers, parts, path = int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
    order = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    start = time.time()
    cert = json.loads(gzip.decompress(path.read_bytes()))
    box = tuple(tuple(Fraction(v) for v in ab) for ab in cert['problem']['box'])
    leaves = [x for x in walk(cert['paving'], box) if x[1]['status'] == 'outside']
    jobs = ((src, options, order, cert['problem'], b, cert['candidates'][n['candidate']])
            for _, n, b in leaves)
    cands, repaired, done = [], 0, 0
    with ProcessPoolExecutor(workers) as pool:
        for (_, node, _), (tree, more, fixed) in zip(leaves, pool.map(confirm, jobs),
                                                      strict=True):
            node.clear()
            node.update(shift(tree, len(cands)))
            cands += more
            repaired += fixed
            done += 1
            if done % 100 == 0:
                print(f'  {time.time() - start:.0f} s: {done} of {len(leaves)},',
                      f'{repaired} repaired', file=sys.stderr, flush=True)
    rows = []
    for k, (node, sub) in enumerate(cut(cert['paving'], box, parts)):
        own = []
        tree = gather(node, cands, own)
        out = {**cert, 'paving': tree, 'candidates': own,
               'problem': {**cert['problem'], 'box': [[str(v) for v in ab] for ab in sub]}}
        name = path if parts == 1 else path.with_name(
            path.name.replace('.json.gz', f'_part{k:02d}.json.gz'))
        name.write_bytes(gzip.compress(json.dumps(out, separators=(',', ':')).encode(), 9,
                                       mtime=0))
        rows.append({'file': name.name, 'leaves': len(own), 'kib': name.stat().st_size // 1024})
    print(json.dumps({'source': sys.argv[1], 'leaves': len(cands), 'repaired': repaired,
                      'both_checkers_accept_every_leaf': True, 'parts': rows,
                      'seconds': round(time.time() - start)}), flush=True)


if __name__ == '__main__':
    main()
