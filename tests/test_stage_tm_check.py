import json
import random
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "studies"))
import stage_tm_check as check  # noqa: E402


def split(box, depth, rng):
    if depth == 0:
        return [box]
    i = 2 * rng.randrange(3)
    at = (box[i] + box[i + 1]) / 2
    left, right = list(box), list(box)
    left[i + 1], right[i] = at, at
    return split(tuple(left), depth - 1, rng) + split(tuple(right), depth - 1, rng)


def write(path, boxes, pieces, b=20):
    show = [[str(v) for v in p] for p in pieces]
    (path / "boxes.json").write_text(json.dumps([[str(v) for v in x] + ["3"] for x in boxes]))
    (path / "out.json").write_text(json.dumps(
        {"b": b, "seconds": 1.0, "rows": [{"index": 0, "tried": 1, "excluded": show, "open": []}]}))
    return [str(path / "boxes.json"), str(path / "out.json")]


def test_accepts_a_tiling_and_refuses_gaps_overlaps_and_shifts(tmp_path):
    rng = random.Random(0)
    boxes = split(check.BOX, 5, rng)
    pieces = [p for box in boxes for p in split(box, 2, rng)]
    assert check.main(write(tmp_path, boxes, pieces)) == 0
    assert check.main(write(tmp_path, boxes, pieces[1:])) == 1
    assert check.main(write(tmp_path, boxes, pieces + pieces[:1])) == 1
    assert check.main(write(tmp_path, boxes, pieces[1:] + pieces[1:2])) == 1
    p = pieces[0]
    thinner = (p[0], p[1] - F(1, 10**30)) + p[2:]
    assert check.main(write(tmp_path, boxes, [thinner] + pieces[1:])) == 1
    assert check.main(write(tmp_path, boxes[1:], pieces)) == 1
