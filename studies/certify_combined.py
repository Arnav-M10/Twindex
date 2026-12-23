"""Generate exact pavings. Set SINGLE=1 for old test. Arguments: workers model:bound ..."""

import sys
from pathlib import Path

import cluster_local
import combine_search as c
import flu_models as f
import order_search as o


def settle(job):
    source, order, box, options = job
    # Optional stop request read by the workers only at the root of a new case.
    model = o.load(*source)
    mode = "single" if c.SINGLE else "weighted"
    if box == model.problem.box and Path(f"../pause-{mode}").exists():
        raise SystemExit(f"Paused before starting {source[1]} ({mode})")
    ok, axis, raw = c.decide(model, box, order, options["meshes"], certify=True)
    return raw if ok else None, axis


if __name__ == "__main__":
    o.settle = settle
    for spec in sys.argv[2:]:
        model, b = spec.split(":")
        make, args = (cluster_local.local, (b,)) if model == "local" else (f.problem, (model, b))
        out = o.pave(make, args, 2, dict(meshes=(8, 32)), int(sys.argv[1]))
        if out["open"]:
            raise RuntimeError("incomplete paving")
        name = spec.replace(":", "_").replace("/", "-") + ("_single" if c.SINGLE else "_weighted")
        o.save(make(*args), out, Path("../certs") / (name + ".json.gz"))
        print(name, len(out["candidates"]), out["seconds"], flush=True)
