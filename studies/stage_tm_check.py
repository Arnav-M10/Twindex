"""Exact coverage check for the TaylorModels.jl re-check of the stage-in-bed infeasibility proof.

studies/external/stage_boxes_tm.jl excludes boxes by validated integration. This script checks,
in rational arithmetic, that the excluded pieces cover the whole parameter box: the input boxes
tile it, and the pieces excluded inside each input box tile that box. Pieces of a tiling lie in
the box, have disjoint interiors and have volumes that add up to its volume. A later pass over
pieces left open by an earlier one is given as a further output file.

Run: python studies/stage_tm_check.py boxes.json out.json [out.json ...]   (plain or .gz)
The saved run is in studies/results/stage_boxes_tm: boxes, first_pass, later_days, last_pieces.
Exit code 0 if the box is covered, 1 if not.
"""
import gzip
import json
import sys
from fractions import Fraction as F
from pathlib import Path

BOX = (F(1), F(6), F(1, 5), F(3), F(1, 10), F(2))


def volume(x):
    return (x[1] - x[0]) * (x[3] - x[2]) * (x[5] - x[4])


def inside(x, y):
    return all(y[i] <= x[i] and x[i + 1] <= y[i + 1] for i in (0, 2, 4))


def overlap(x, y):
    return all(max(x[i], y[i]) < min(x[i + 1], y[i + 1]) for i in (0, 2, 4))


def tiles(pieces, box):
    """Whether the pieces cover the box exactly, without overlapping interiors."""
    if any(volume(p) <= 0 or not inside(p, box) for p in pieces):
        return False
    if sum(map(volume, pieces)) != volume(box):
        return False
    order = sorted(pieces)
    for i, p in enumerate(order):
        for q in order[i + 1:]:
            if q[0] >= p[1]:
                break
            if overlap(p, q):
                return False
    return True


def uncovered(boxes, pieces):
    """Indices of the input boxes that the excluded pieces do not tile."""
    held = [[] for _ in boxes]
    for p in pieces:
        homes = [k for k, box in enumerate(boxes) if inside(p, box)]
        if len(homes) != 1:
            raise ValueError(f"piece {p} lies in {len(homes)} input boxes")
        held[homes[0]].append(p)
    return [k for k, box in enumerate(boxes) if not tiles(held[k], box)]


def read(name):
    raw = Path(name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def main(argv):
    boxes = [tuple(F(v) for v in x[:6]) for x in read(argv[0])]
    if not tiles(boxes, BOX):
        print("the input boxes do not tile the parameter box")
        return 1
    runs = [read(name) for name in argv[1:]]
    if len({run["b"] for run in runs}) != 1:
        print("the runs use different bounds")
        return 1
    pieces = [tuple(map(F, p)) for run in runs for row in run["rows"] for p in row["excluded"]]
    missing = uncovered(boxes, pieces)
    print(f"bound {runs[0]['b']}: {len(boxes)} input boxes tile the parameter box; "
          f"{len(pieces)} excluded pieces; {len(missing)} input boxes not covered")
    print(f"{sum(row['tried'] for run in runs for row in run['rows'])} integrations, "
          f"{sum(run['seconds'] for run in runs):.0f} s summed over processes")
    if missing:
        print("not covered:", missing[:20])
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
