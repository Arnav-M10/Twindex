"""Run both public APIs after closing and reopening a gzip file."""

import gzip
import hashlib
import json
import time
from pathlib import Path

import twindex_ref
from twindex.checker import check_certificate

BUNDLE = Path(__file__).resolve().parent / "results" / "weighted_practice"


def audit(name, obj, cells=1):
    p = (BUNDLE / "certs") / (name + ".json.gz")
    p.write_bytes(gzip.compress(json.dumps(obj, separators=(",", ":")).encode(), mtime=0))
    raw = p.read_bytes()
    a = json.loads(gzip.decompress(raw))
    t = time.perf_counter()
    cpu = time.process_time()
    m = check_certificate(a, depth=3)
    u = time.perf_counter()
    r = twindex_ref.check_certificate(a, cells=cells)
    if r["verdict"] != "VALID" and cells == 1 and m.verdict.value == "VALID":
        cells = 8
        r = twindex_ref.check_certificate(a, cells=cells)
    v = time.perf_counter()
    cs = a.get("candidates", a.get("witnesses", [a.get("candidate")]))
    row = dict(
        path=str(p)[3:],
        sha256=hashlib.sha256(raw).hexdigest(),
        bytes=len(raw),
        candidates=len(cs),
        pieces=sum(len(c["pieces"]) for c in cs),
        multi=sum(len(c.get("weights", [])) > 1 for c in cs),
        main=m.verdict.value,
        reference=r["verdict"],
        cells=cells,
        main_s=round(u - t, 4),
        ref_s=round(v - u, 4),
        cpu=round(time.process_time() - cpu, 4),
    )
    print(row, str(m.reasons)[:120], flush=True)
    p.with_suffix(".metrics").write_text(json.dumps(row))
    return row
