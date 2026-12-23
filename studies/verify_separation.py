"""Replay a matched pair of lower/upper certificates using the standard library.
Run from Twindex with PYTHONPATH=. python studies/verify_separation.py 4 0.03
"""

import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

import chain_lower

from twindex.checker import check_certificate
from twindex_ref import check_certificate as reference


def require(ok):
    if not ok:
        raise ValueError("failed certificate or mismatched input")


def replay_box(obj):
    require(check_certificate(obj).verdict.value == "VALID")
    require(any(reference(obj, cells=n)["verdict"] == "VALID" for n in (1, 8)))
    return 1


def verify(offset, workers):
    chain_path = Path(f"../chains/local_{offset}.json")
    data = json.loads(chain_path.read_text())
    chain_lower.check(chain_path, workers)
    path = Path(f"../certs/local_{offset}_weighted.json.gz")
    obj = json.loads(gzip.decompress(path.read_bytes()))
    bound = F(data["bound"], chain_lower.D)
    require(bound == F("23.864657") - F(offset))
    expected = dict(
        model=dict(
            states=["S", "I", "B"],
            params=["beta", "gamma", "delta"],
            rhs=["(-1)*S*I*beta", "(-1)*I*gamma + S*I*beta", "(-1)*B*delta + I*gamma"],
            initial=["(759/763)", "(1/763)", "(3/763)"],
            observables={"I": "B"},
        ),
        measurements=[[str(j + 1), "I", str(F(y, 763))] for j, y in enumerate(chain_lower.Y)],
        epsilon=str(bound / 763),
        target=0,
        box=[["6839/2500", "7339/2500"], ["4459/5000", "5459/5000"], ["213/500", "233/500"]],
    )
    require(obj["problem"] == expected)

    def leaves(node, box):
        if "split" not in node:
            i = node["candidate"]
            require(
                node["status"] == "outside" and type(i) is int and 0 <= i < len(obj["candidates"])
            )
            yield dict(
                format="twindex-certificate",
                version=2,
                kind="box_ode",
                problem=expected,
                box=box,
                candidate=obj["candidates"][i],
                claim=dict(status="outside"),
            )
            return
        j = node["split"]
        require(type(j) is int and 0 <= j < 3)
        a, b = box[j]
        t = node["at"]
        require(F(a) < F(t) < F(b))
        for kid, piece in zip(node["children"], [[a, t], [t, b]], strict=True):
            yield from leaves(kid, box[:j] + [piece] + box[j + 1 :])

    with ProcessPoolExecutor(workers) as pool:
        n = sum(pool.map(replay_box, leaves(obj["paving"], expected["box"])))
    print("weighted upper", n, "single lower", len(data["points"]), flush=True)
    require(n < len(data["points"]))


if __name__ == "__main__":
    for value in sys.argv[2:]:
        verify(value, int(sys.argv[1]))
