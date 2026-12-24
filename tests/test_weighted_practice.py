"""The stored weighted pavings: the stage tree tiles its box, and the small files replay."""
import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "studies"))
import weighted_practice_check as check  # noqa: E402


def test_stage_tree_tiles_the_box():
    leaves = check.stage_leaves()
    assert len(leaves) == 1345
    assert sum(len(c["candidate"].get("weights", ())) > 1 for c in leaves) == 469


def test_stage_leaf_replays():
    assert check.both(check.stage_leaves()[0]) == ("VALID", "VALID")


@pytest.mark.parametrize("name,leaves", [("tight-weighted", 77), ("tight-single", 454)])
def test_bod_pavings(name, leaves):
    cert = json.loads(gzip.decompress((check.BUNDLE / "certs" / f"{name}.json.gz").read_bytes()))
    assert cert["kind"] == "paving_ode" and cert["claim"] == {"upper": "101/500"}
    assert len(cert["candidates"]) + 1 == leaves
    assert check.both(cert) == ("VALID", "VALID")
