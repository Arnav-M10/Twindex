"""Independent check of the weighted pavings in studies/results/weighted_practice.

Written separately from the scripts that produced them (studies/stage_budget.py and others).
For the model with a stage in bed at a bound of 20 pupils it rebuilds the tree of boxes from
the root by midpoint bisection, compares every box, the model, the data and the bound exactly,
and (unless --tree) replays every leaf with both checkers. The other files are replayed whole.

Run: PYTHONPATH=. python studies/weighted_practice_check.py [--tree] [workers]
"""
import gzip
import json
import sys
import tarfile
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

BUNDLE = Path(__file__).resolve().parent / "results" / "weighted_practice"
DATA = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
BOX = [["1", "6"], ["1/5", "3"], ["1/10", "2"]]


def both(cert):
    from twindex.checker import check_certificate
    from twindex_ref import check_certificate as reference

    main = check_certificate(cert).verdict.value
    second = None
    for cells in (1, 8, 16):
        second = reference(cert, cells)["verdict"]
        if second == "VALID":
            break
    return main, second


@lru_cache(maxsize=1)
def stage_leaves():
    """The leaves of the stage paving, after an exact check that they tile the box."""
    tree = json.loads((BUNDLE / "Stage.json").read_text())
    problem, axes = tree["problem"], tree["axes"]
    assert tree["open"] == [] and problem["box"] == BOX and F(problem["epsilon"]) == F(20, 763)
    assert [(F(t), F(y)) for t, _, y in problem["measurements"]] == [
        (F(day), F(count, 763)) for day, count in enumerate(DATA, 1)]
    with tarfile.open(BUNDLE / "stage_certs.tar") as tar:
        certs = {m.name[len("certs/stage-"):-len(".json.gz")]:
                 json.loads(gzip.decompress(tar.extractfile(m).read()))
                 for m in tar.getmembers()}
    seen = []

    def walk(name, box):
        if name in certs:
            cert = certs[name]
            assert cert["kind"] == "box_ode" and cert["claim"] == {"status": "outside"}
            assert cert["problem"] == problem and [[F(a), F(b)] for a, b in cert["box"]] == box
            seen.append(name)
            return
        axis = axes[name]
        lo, hi = box[axis]
        for suffix, side in (("0", [lo, (lo + hi) / 2]), ("1", [(lo + hi) / 2, hi])):
            walk(name + suffix, [side if i == axis else list(b) for i, b in enumerate(box)])

    walk("r", [[F(a), F(b)] for a, b in BOX])
    assert sorted(seen) == sorted(certs), "files outside the tree"
    return [certs[name] for name in sorted(certs)]


def main():
    leaves = stage_leaves()
    several = sum(len(c["candidate"].get("weights", ())) > 1 for c in leaves)
    print(f"stage in bed, 20 pupils: {len(leaves)} leaves tile the box, {several} use several data")
    if "--tree" in sys.argv:
        return
    workers = int(sys.argv[-1]) if sys.argv[-1].isdigit() else 2
    small = [json.loads(gzip.decompress(p.read_bytes()))
             for p in sorted((BUNDLE / "certs").glob("*.gz"))]
    with ProcessPoolExecutor(workers) as pool:
        verdicts = list(pool.map(both, small + leaves, chunksize=4))
    bad = [v for v in verdicts if v != ("VALID", "VALID")]
    print(f"{len(verdicts)} certificates replayed by both checkers, {len(bad)} not VALID in both")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
