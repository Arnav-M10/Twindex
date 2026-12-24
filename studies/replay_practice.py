"""Standard-library verification of the saved proofs and the exact stage tree."""

import csv
import gzip
import hashlib
import json
import sys
from fnmatch import fnmatchcase
from fractions import Fraction as F
from math import prod
from pathlib import Path

from twindex.checker import check_certificate
from twindex_ref import check_certificate as reference

BUNDLE = Path(__file__).resolve().parent / "results" / "weighted_practice"


def read(row):
    b = (BUNDLE / row["path"]).read_bytes()
    if hashlib.sha256(b).hexdigest() != row["sha256"]:
        raise ValueError(row["path"])
    return json.loads(gzip.decompress(b))


def verify(row, obj):
    a = check_certificate(obj, depth=3).verdict.value
    b = reference(obj, cells=int(row["cells"]))["verdict"]
    if (a, b) != ("VALID", "VALID"):
        raise ValueError(row["path"], a, b)


def single_fails(obj):
    """Exact same-candidate control on the verified prefix for the school B observation."""
    from bisect import bisect_left

    c = obj["candidate"]
    if len(c.get("weights", [])) < 2:
        return False
    problem = obj["problem"]
    meas = problem["measurements"]
    if problem["model"]["observables"] != {"I": "B"}:
        raise ValueError("unexpected observable")
    end = max(F(meas[i][0]) for i, _ in c["weights"])
    breaks = list(map(F, c["breaks"]))
    half = [(F(y) - F(x)) / 2 for x, y in obj["box"]]
    for t, _, y in meas:
        if F(t) > end:
            continue
        k = bisect_left(breaks, F(t)) - 1
        x = (F(t) - breaks[k]) / (breaks[k + 1] - breaks[k])

        def value(pieces, k=k, x=x):
            return sum(F(a) * x**i for i, a in enumerate(pieces[k][2]))

        spread = sum(
            abs(value(term["pieces"]))
            * prod(h**e for h, e in zip(half, term["powers"], strict=True))
            for term in c["expansion"]
        )
        if abs(value(c["pieces"]) - F(y)) > F(problem["epsilon"]) + value(c["envelope"]) + spread:
            return False
    return True


def stage(rows, replay=True):
    tree = json.loads((BUNDLE / "Stage.json").read_text())
    problem = tree["problem"]
    prior = tuple((F(a), F(b)) for a, b in problem["box"])
    if prior != ((1, 6), (F("0.2"), 3), (F("0.1"), 2)) or F(problem["epsilon"]) != F(20, 763):
        raise ValueError("unexpected prior or tolerance")
    counts = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
    expected = dict(
        states=["S", "I", "B"],
        params=["beta", "gamma", "delta"],
        rhs=["(-1)*S*I*beta", "(-1)*I*gamma + S*I*beta", "(-1)*B*delta + I*gamma"],
        initial=["(759/763)", "(1/763)", "(3/763)"],
        observables={"I": "B"},
    )
    if problem["model"] != expected or "noise" in problem or problem["target"] != 0:
        raise ValueError("unexpected model or noise")
    if problem["measurements"] != [[str(i), "I", str(F(y, 763))] for i, y in enumerate(counts, 1)]:
        raise ValueError("unexpected observations")
    files = {r["path"]: r for r in rows if r["path"].startswith("certs/stage-")}
    stack = [("r", prior)]
    splits = dict(tree["axes"])
    unresolved = set(tree["open"])
    count = remaining = needed = 0
    fraction = F(0)
    while stack:
        key, box = stack.pop()
        if key in splits:
            j = splits.pop(key)
            if type(j) is not int or not 0 <= j < 3:
                raise ValueError(key)
            a, b = box[j]
            mid = (a + b) / 2
            for tag, side in zip("01", ((a, mid), (mid, b)), strict=True):
                stack.append((key + tag, box[:j] + (side,) + box[j + 1 :]))
        elif key in unresolved:
            unresolved.remove(key)
            remaining += 1
        else:
            row = files.pop("certs/stage-" + key + ".json.gz")
            obj = read(row)
            if (
                obj["kind"] != "box_ode"
                or obj["problem"] != problem
                or obj["claim"] != {"status": "outside"}
                or tuple((F(x), F(y)) for x, y in obj["box"]) != box
            ):
                raise ValueError(key)
            if replay:
                verify(row, obj)
            needed += single_fails(obj)
            count += 1
            fraction += F(1, 2 ** (len(key) - 1))
    if files or splits or unresolved or (remaining == 0) != (fraction == 1):
        raise ValueError("inconsistent cover")
    print(
        "outside",
        count,
        "unresolved",
        remaining,
        "volume fraction",
        fraction,
        "no single on prefix",
        needed,
    )
    return count, remaining, fraction, needed


def ranges(rows):
    """Match lower and upper proof inputs and reconstruct all retained target hulls."""

    def normalized(obj):
        d = obj["problem"].copy()
        d.setdefault("noise", [d["epsilon"]] * len(d["measurements"]))
        return d

    for key in ("sir40", "theo", "bod", "tight", "four"):
        source = "bod" if key == "tight" else key
        pair = read(next(r for r in rows if r["path"] == f"certs/{source}-pair.json.gz"))
        j = pair["problem"]["target"]
        twins = [F(w["theta"][j]) for w in pair["witnesses"]]
        for row in rows:
            if row["kind"] != "paving_ode" or not row["path"].startswith(f"certs/{key}-"):
                continue
            obj = read(row)
            if normalized(pair) != normalized(obj):
                raise ValueError(row["path"])
            retained = []
            stack = [(obj["paving"], tuple(map(F, obj["problem"]["box"][j])))]
            while stack:
                node, ab = stack.pop()
                if "split" in node:
                    x = F(node["at"])
                    children = [(ab[0], x), (x, ab[1])] if node["split"] == j else [ab, ab]
                    stack.extend(zip(node["children"], children, strict=True))
                elif node["status"] == "unresolved":
                    retained.append(ab)
            if not all(any(lo <= v <= hi for lo, hi in retained) for v in twins):
                raise ValueError(row["path"])
            print(row["path"], min(a for a, b in retained), max(b for a, b in retained))


if __name__ == "__main__":
    with (BUNDLE / "Manifest.csv").open() as f:
        rows = list(csv.DictReader(f))
    selector = sys.argv[1] if len(sys.argv) > 1 else "all"
    if selector in {"all", "stage", "geometry"}:
        stage(rows, selector != "geometry")
    if selector in {"ranges", "all"}:
        ranges(rows)
    if selector not in {"geometry", "stage", "ranges"}:
        selected = [
            r
            for r in rows
            if (
                not r["path"].startswith("certs/stage-")
                if selector == "all"
                else fnmatchcase(r["path"], selector)
            )
        ]
        if not selected:
            raise ValueError(selector)
        for row in selected:
            verify(row, read(row))
            print(row["path"], "VALID VALID")
