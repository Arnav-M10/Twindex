"""The model-specific separation study: two programs per claim, and they reject false claims."""
import copy
import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "studies" / "results" / "school_separation"
sys.path.insert(0, str(ROOT / "studies" / "school_separation"))

import main_chain  # noqa: E402
import main_tree  # noqa: E402
import second_chain  # noqa: E402
import second_tree  # noqa: E402

FAIL = (ValueError, TypeError, KeyError, IndexError, ArithmeticError)
TREES = (main_tree.check, second_tree.verify)
CHAINS = (main_chain.verify, second_chain.verify)


def load(name):
    return json.loads(gzip.decompress((DATA / name).read_bytes()))


@pytest.fixture(scope="module")
def tree():
    return load("local-exterior.json.gz")


@pytest.fixture(scope="module")
def chain():
    obj = load("full-fine-chain.json.gz")
    assert len(obj["points"]) == 13600 and obj["bound"] == 23864657900000
    obj["points"] = obj["points"][:25]
    return obj


@pytest.mark.parametrize("check", TREES)
def test_exterior_tree_is_accepted(tree, check):
    out = check(tree)
    assert (out["outside_leaves"], out["unresolved_leaves"]) == (531, 10)


@pytest.mark.parametrize("check", TREES)
@pytest.mark.parametrize("change", [("tol", "23.95"), ("claim", "empty"), ("area", "full")])
def test_false_tree_claims_are_rejected(tree, check, change):
    bad = {**tree, change[0]: change[1]}
    with pytest.raises(FAIL):
        check(bad)


@pytest.mark.parametrize("check", TREES)
def test_tree_with_flipped_weights_is_rejected(tree, check):
    bad = copy.deepcopy(tree)
    node = bad["tree"]
    while type(node[0]) is int:
        parent, node = node, node[1]
    parent[1] = [[day, -weight] for day, weight in node]
    with pytest.raises(FAIL):
        check(bad)


@pytest.mark.parametrize("check", CHAINS)
def test_chain_is_accepted(chain, check):
    assert check(chain)["single_lower"] == 25


@pytest.mark.parametrize("check", CHAINS)
def test_false_chains_are_rejected(chain, check):
    pts = chain["points"]
    cases = [
        {**chain, "bound": 20 * 10**12},                       # no corner fits every day
        {**chain, "points": [pts[1], pts[0], *pts[2:]]},       # not monotone
        {**chain, "points": [pts[0], pts[0]]},                 # a repeated point
        {**chain, "points": [[10**12, 10**12, 10**12], *pts]}, # a far point of the prior
    ]
    for bad in cases:
        with pytest.raises(FAIL):
            check(bad)
