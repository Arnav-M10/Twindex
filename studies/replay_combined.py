"""Replay whole saved trees through both public certificate entry points."""

import gzip
import json
import sys
from pathlib import Path

from twindex.checker import check_certificate
from twindex_ref import check_certificate as reference


def replay(path):
    obj = json.loads(gzip.decompress(Path(path).read_bytes()))
    main = check_certificate(obj)
    ref = reference(obj, cells=1)
    if ref["verdict"] == "INCONCLUSIVE":
        ref = reference(obj, cells=8)
    if main.verdict.value != "VALID" or ref["verdict"] != "VALID" or ref["unresolved_leaves"]:
        raise RuntimeError(path, main.verdict, ref["verdict"])
    return (
        path,
        ref["outside_leaves"],
        sum(len(c.get("weights", [])) > 1 for c in obj["candidates"]),
        main.verdict.value,
        ref["verdict"],
    )


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        for row in pool.map(replay, sys.argv[2:]):
            print(*row, flush=True)
