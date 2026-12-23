"""Audit the tree geometry and input identity separately from ODE replay."""

import csv
import gzip
import hashlib
import json
import sys
from fractions import Fraction as F
from math import prod
from pathlib import Path

import cluster_local
import flu_models

from twindex.ode_bounds import make_certificate_bounds_ode


def check_margin(problem, box, cand):
    """Recompute the flu support function from raw JSON. Tube validity checked separately."""
    state = problem["model"]["states"].index(problem["model"]["observables"]["I"])
    data = problem["measurements"]
    times = list(map(F, cand["breaks"]))
    radius = [(hi - lo) / 2 for lo, hi in box]
    weights = cand["weights"]
    if not weights or len({i for i, _ in weights}) != len(weights):
        raise ValueError("bad support")
    total = F(0)
    variation = {}
    for i, a in weights:
        if type(i) is not int or not 0 <= i < len(data) or not F(a):
            raise ValueError("bad weight")
        w = F(a)
        t, obs, y = data[i]
        if obs != "I":
            raise ValueError("unexpected observable")
        k = next(k for k, end in enumerate(times[1:]) if end >= F(t))
        x = (F(t) - times[k]) / (times[k + 1] - times[k])

        def value(pieces, k=k, x=x):
            return sum(F(c) * x**j for j, c in enumerate(pieces[k][state]))

        total += w * (value(cand["pieces"]) - F(y)) - abs(w) * (
            F(problem["epsilon"]) + value(cand["envelope"])
        )
        for term in cand.get("expansion", []):
            powers = tuple(term["powers"])
            factor = prod(r**j for r, j in zip(radius, powers, strict=True))
            variation[powers] = variation.get(powers, F(0)) + w * factor * value(term["pieces"])
    if total <= sum(map(abs, variation.values())):
        raise ValueError("nonpositive combined margin")


def audit(path):
    raw = path.read_bytes()
    obj = json.loads(gzip.decompress(raw))
    model, value, rule = path.name.removesuffix(".json.gz").rsplit("_", 2)
    if model != "toy":
        pr = cluster_local.local(value) if model == "local" else flu_models.problem(model, value)
        if obj["problem"] != make_certificate_bounds_ode(pr, [], {}, 0)["problem"]:
            raise ValueError("unexpected model, data, prior or bound")
    prior = [tuple(map(F, ab)) for ab in obj["problem"]["box"]]
    seen = []

    def walk(node, box):
        if "split" not in node:
            if node["status"] != "outside":
                raise ValueError("retained box")
            if model != "toy" and rule == "weighted":
                check_margin(obj["problem"], box, obj["candidates"][node["candidate"]])
            seen.append(node["candidate"])
            return
        j = node["split"]
        lo, hi = box[j]
        cut = F(node["at"])
        if not (lo < cut < hi and 2 * cut == lo + hi):
            raise ValueError("unexpected split")
        for kid, interval in zip(node["children"], [(lo, cut), (cut, hi)], strict=True):
            child = box.copy()
            child[j] = interval
            walk(kid, child)

    walk(obj["paving"], prior)
    candidates = obj["candidates"]
    if sorted(seen) != list(range(len(candidates))) or F(obj["claim"]["upper"]) != 0:
        raise ValueError("wrong coverage or claim")
    if rule == "single" and any("weights" in c for c in candidates):
        raise ValueError("unexpected weights")
    return [
        path.name,
        len(seen),
        sum(len(c.get("weights", [])) > 1 for c in candidates),
        hashlib.sha256(raw).hexdigest(),
    ]


if __name__ == "__main__":
    output = csv.writer(sys.stdout)
    output.writerow(["certificate", "outside", "multiple_measurements", "sha256"])
    for p in sorted(Path("../certs").glob("*.json.gz")):
        output.writerow(audit(p))
