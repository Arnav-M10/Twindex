"""Persistent weighted tree. One proof per leaf. Run in a fresh output directory."""

import csv
import json
import os
import resource
import sys
import time
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

import combine_search as s
import numpy as np
import order_search as o
from audit_saved import audit
from flu_models import problem

BUNDLE = Path(__file__).resolve().parent / "results" / "weighted_practice"

root = (BUNDLE / "stage")
pr = problem("sibr", 20)
model = o.Model(pr)
s.SINGLE = False
s.TOL = 1e-5


def try_leaf(name, box):
    centre = [float(a + b) / 2 for a, b in box]
    half = [(b - a) / 2 for a, b in box]
    widths = list(map(float, half))
    sol = model.jets(centre, widths, 2)
    v = np.einsum("is,smi->mi", model.obs, sol(model.at).reshape(model.n, -1, len(model.at)))
    v[0] += model.shift
    zero = np.zeros(len(model.y))
    top, w = s.weights(v, model.y, model.b, zero, np.ones(len(zero), bool))
    if top > s.TOL:
        first = next(
            t
            for t in sorted(set(model.at))
            if s.weights(v, model.y, model.b, zero, model.at <= t)[0] > s.TOL
        )
        for degree, bits, mesh in [(5, 24, 4), (8, 40, 4), (8, 40, 8), (8, 40, 16), (8, 40, 32)]:
            eps = zero.copy()
            seen = np.zeros(len(zero), bool)

            def done(ids, e, eps=eps, seen=seen):
                for i in ids:
                    eps[i] = 1.04 * np.abs(model.obs[i]) @ e + 0.5 * s.TOL * model.b[i]
                    seen[i] = True
                if model.at[ids[0]] < first:
                    return None
                margin, ws = s.weights(v, model.y, model.b, eps, seen)
                return ws if margin > s.TOL else None

            got = s.envelope_all(model, sol, centre, widths, 2, mesh, (degree, bits), 0.12, done)
            if got is None:
                continue
            count, bars, ws = got
            cand = o.candidate(model, sol, centre, half, 2, mesh, count, bars, degree, bits)
            weights = tuple((i, F(str(float(x)))) for i, x in enumerate(ws) if x)
            if len(weights) > 1:
                cand = replace(cand, weights=weights)
            obj = o.make_certificate_bounds_ode(pr, [cand], {}, 0)
            obj.update(
                kind="box_ode",
                candidate=obj.pop("candidates")[0],
                box=[[str(x), str(y)] for x, y in box],
                claim={"status": "outside"},
            )
            del obj["paving"]
            row = audit("stage-" + name, obj)
            if row["main"] == row["reference"] == "VALID":
                return None
        t = np.linspace(0, first, 60)
        cut = sum(
            d.max(1)
            for d in model.defects(list(sol(t).reshape(model.n, -1, 60)), centre, widths, 2, 3)
        )
        scores = [
            sum(cut[m] for m, a in enumerate(o.powers(3, 3)) if sum(a) == 3 and a[j])
            for j in range(3)
        ]
    else:
        cost = np.abs(v @ w) if w is not None else np.zeros(len(v))
        scores = [
            sum(
                cost[m] + 0.03 * max(abs(v[m] / model.b))
                for m, a in enumerate(o.powers(3, 2))
                if a[j]
            )
            for j in range(3)
        ]
    return int(np.argmax(scores))


def write(file, data):
    tmp = file.with_suffix(".tmp")
    tmp.write_text(json.dumps(data))
    tmp.replace(file)


def submit(name, box):
    write(root / (name + ".todo"), [[str(x), str(y)] for x, y in box])


def finish():
    """Bind paths to exact midpoint boxes and report the unfinished frontier too."""
    from replay_practice import stage

    tree = dict(problem=o.make_certificate_bounds_ode(pr, [], {}, 0)["problem"], axes={}, open=[])
    stack = ["r"]
    rows = []
    total = 0.0
    while stack:
        name = stack.pop()
        path = root / (name + ".done")
        if not path.exists():
            tree["open"].append(name)
            continue
        axis, seconds, _ = json.loads(path.read_text())
        total += seconds
        if axis is None:
            record = (BUNDLE / "certs") / ("stage-" + name + ".json.metrics")
            row = json.loads(record.read_text())
            if row["main"] != "VALID" or row["reference"] != "VALID":
                raise ValueError(name)
            rows.append(row)
        else:
            tree["axes"][name] = axis
            stack.extend([name + "1", name + "0"])
    write((BUNDLE / "Stage.json"), tree)
    if rows:
        with (BUNDLE / "Manifest.csv").open("w") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print("CPU seconds inside node evaluation", total)
    stage(rows, replay=False)


def worker(worker_id):
    if os.getpriority(os.PRIO_PROCESS, 0) < 10:
        raise RuntimeError("requires nice -n 10")
    resource.setrlimit(resource.RLIMIT_CPU, (2600, 2610))
    t = time.process_time()
    while time.process_time() - t < 2510:
        jobs = sorted(root.glob("*.todo"), key=lambda p: (len(p.stem), p.stem))
        if not jobs:
            if not list(root.glob("*.busy")):
                break
            time.sleep(0.5)
            continue
        job = jobs[0]
        busy = job.with_suffix(".busy")
        try:
            job.rename(busy)
        except FileNotFoundError:
            continue
        name = job.stem
        box = tuple((F(a), F(b)) for a, b in json.loads(busy.read_text()))
        if len(name) > 55:
            busy.rename(job.with_suffix(".open"))
            continue
        start = time.process_time()
        j = try_leaf(name, box)
        if j is not None:
            x, y = box[j]
            mid = (x + y) / 2
            for tag, side in zip("01", ((x, mid), (mid, y)), strict=True):
                submit(name + tag, box[:j] + (side,) + box[j + 1 :])
        write(job.with_suffix(".done"), [j, time.process_time() - start, worker_id])
        busy.unlink()
        print("progress", worker_id, name, j, time.process_time() - t, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "init":
        root.mkdir()
        (BUNDLE / "certs").mkdir(exist_ok=True)
        submit("r", pr.box)
    elif sys.argv[1] == "finish":
        finish()
    else:
        worker(sys.argv[1])
