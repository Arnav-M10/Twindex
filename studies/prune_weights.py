"""Prune only fully outside subtrees. A new interior leaf must pass both exact local tests."""

import gzip
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import combine_search as search
from audit_saved import audit
from order_search import Model

from twindex.ode import parse_certificate_ode

root = Path("studies/results/real_data_runs")
files = {
    "sir20": "flu_models/sir_b20_order2",
    "sir40": "flu_models/sir_b40_order2",
    "theo": "theophylline/paving_b1_order2",
    "sat": "flu_models/sat_b20_order2",
}


def run(key, mode):
    start = time.process_time()
    obj = json.loads(gzip.decompress((root / (files[key] + ".json.gz")).read_bytes()))
    if mode == "original":
        return audit(key + "-" + mode, obj)
    search.TOL = 1e-5
    search.SINGLE = mode == "single"
    d = obj["problem"]
    dummy = dict(
        theta=[x[0] for x in d["box"]],
        breaks=["0", "1"],
        pieces=[[["0"] for _ in d["model"]["states"]]],
        delta="1",
    )
    pr = parse_certificate_ode(
        dict(
            format=obj["format"],
            version=obj["version"],
            problem=d,
            kind="witness_ode",
            witnesses=[dummy],
        )
    )[1]
    model = Model(pr)
    out = []

    def eligible(node):
        return (
            all(map(eligible, node["children"])) if "split" in node else node["status"] == "outside"
        )

    def visit(node, box):
        if not eligible(node) and "split" not in node:
            return node
        if "split" in node:
            if eligible(node):
                ok, _, c = search.decide(model, box, 2, (4, 8, 16, 32), True)
                if ok:
                    out.append(c)
                    return dict(status="outside", candidate=len(out) - 1)
            j, t = node["split"], F(node["at"])
            x, y = box[j]
            return {
                **node,
                "children": [
                    visit(child, box[:j] + (side,) + box[j + 1 :])
                    for child, side in zip(node["children"], [(x, t), (t, y)], strict=True)
                ],
            }
        out.append(obj["candidates"][node["candidate"]])
        return dict(status="outside", candidate=len(out) - 1)

    tree = visit(obj["paving"], pr.box)
    print("search_cpu", time.process_time() - start, flush=True)
    return audit(key + "-" + mode, {**obj, "candidates": out, "paving": tree})


if __name__ == "__main__":
    run(*sys.argv[1:])
