"""Prove again the leaves of a paving that the second checker leaves undecided.

    PYTHONPATH=.:studies python studies/repair.py IN OUT VERDICTS range|fit ARGS

IN and OUT are .json.gz files, ARGS as in single_counts.py. VERDICTS has one JSON object per leaf
(leaf, verdict), in the order of ``leaves`` below. For each undecided leaf the envelope is computed
with more slack; if no candidate passes both checkers the leaf is halved. All other leaves keep
their proofs. Five processes.
"""
import gzip
import json
import sys
from fractions import Fraction as F
from multiprocessing import Pool

import numpy as np
import order_search as search
import range_counts
from single_counts import OPTIONS, at_level, fit

from twindex.ode_bounds import _candidate_dict, check_box_ode
from twindex_ref import ode as ref


def leaves(tree, box):
    stack, out = [(tree, [tuple(ab) for ab in box])], []
    while stack:
        node, box = stack.pop()
        if "split" in node:
            axis, at = node["split"], F(node["at"])
            lo, hi = list(box), list(box)
            lo[axis], hi[axis] = (box[axis][0], at), (at, box[axis][1])
            stack += [(node["children"][0], lo), (node["children"][1], hi)]
        elif node["status"] == "outside":
            out.append((node, box))
    return out


def prove(source, raw, box):
    """A candidate that both checkers accept, or None."""
    model = search.load(*source)
    centre = [float(a + b) / 2 for a, b in box]
    half = [float(b - a) / 2 for a, b in box]
    sol = model.jets(centre, half, 2)
    y = sol(model.at).reshape(model.n, -1, len(model.at))
    v = np.einsum("is,smi->mi", model.obs, y)
    gap = np.abs(v[0] + model.shift - model.y) - np.abs(v[1:]).sum(0) - model.b
    if not (gap > 0).any():
        return None
    second = ref.load_problem(raw)
    for slack in (.6, .4, .25, .15):
        for degree, bits in OPTIONS["fits"]:
            for per_unit in OPTIONS["meshes"]:
                got = search.envelope(model, sol, centre, half, 2, gap, per_unit, (degree, bits),
                                      slack, OPTIONS["reserve"])
                if got is None:
                    continue
                cand = search.candidate(model, sol, centre, half, 2, per_unit, *got, degree, bits)
                if check_box_ode(model.problem, box, cand, 3).verdict.value != "VALID":
                    continue
                out = json.loads(json.dumps(_candidate_dict(cand)))
                if ref.check_box(second, box, ref.load_candidate(out, second), 8)[
                        "verdict"] == "VALID":
                    return out
    return None


def settle(args, depth=0):
    """A node of the paving, with the candidates in place of their numbers."""
    source, raw, box = args
    found = prove(source, raw, box)
    if found:
        return {"status": "outside", "candidate": found}
    if depth == 4:
        return None
    best = None
    for axis, (lo, hi) in enumerate(box):
        mid, kids = (lo + hi) / 2, []
        for part in ((lo, mid), (mid, hi)):
            kids.append(settle((source, raw, [part if i == axis else ab
                                              for i, ab in enumerate(box)]), depth + 3))
        if all(kids):
            return {"split": axis, "at": str(mid), "children": kids}
        if best is None or sum(map(bool, kids)) > best[0]:
            best = sum(map(bool, kids)), axis, mid, kids
    _, axis, mid, kids = best
    for i, part in enumerate(((box[axis][0], mid), (mid, box[axis][1]))):
        kids[i] = kids[i] or settle((source, raw, [part if j == axis else ab
                                                   for j, ab in enumerate(box)]), depth + 1)
    return {"split": axis, "at": str(mid), "children": kids} if all(kids) else None


def main():
    old, new, verdicts, kind, name, *rest = sys.argv[1:]
    if kind == "range":
        source = range_counts.problem, (name, F(rest[0]), int(rest[1]))
    else:
        source = at_level, fit(name, *map(float, rest))
    with gzip.open(old) as f:
        cert = json.load(f)
    todo = sorted(r["leaf"] for r in map(json.loads, open(verdicts)) if r["verdict"] != "VALID")
    box = [tuple(F(v) for v in ab) for ab in cert["problem"]["box"]]
    found = leaves(cert["paving"], box)
    with Pool(5) as pool:
        nodes = pool.map(settle, [(source, cert["problem"], found[i][1]) for i in todo], 1)

    def number(node, first):
        if "split" in node:
            for i, kid in enumerate(node["children"]):
                number(kid, first if i == 0 else None)
            return
        if first is None:
            cert["candidates"].append(node["candidate"])
            first = len(cert["candidates"]) - 1
        cert["candidates"][first], node["candidate"] = node["candidate"], first

    for i, node in zip(todo, nodes, strict=True):
        if node is None:
            print("leaf", i, "not repaired")
            continue
        number(node, found[i][0]["candidate"])
        print("leaf", i, "split" if "split" in node else "same box", flush=True)
        found[i][0].clear()
        found[i][0].update(node)
    with open(new, "wb") as f:
        f.write(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), 9, mtime=0))
    print(len(cert["candidates"]), "excluded boxes")


if __name__ == "__main__":
    main()
