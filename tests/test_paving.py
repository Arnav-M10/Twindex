from fractions import Fraction as F

import pytest

from twindex.certificate import (
    MAX_PAVING_DEPTH,
    MAX_PAVING_NODES,
    CertificateError,
    make_paving_certificate,
    parse_certificate,
)
from twindex.checker import Verdict, check_certificate
from twindex.model import Problem
from twindex.poly import Poly

X = Poly.x()
W = (X - X**2).scale(F(1, 2))
SENSORS = [F(i, 6) for i in range(1, 6)]
EPS = F(1, 1000)
INSIDE = {"status": "inside", "p": 0}
OUTSIDE = {"status": "outside", "p": 0}
UNRESOLVED = {"status": "unresolved"}


def problem(hi=2, shift=F(0), target=0):
    return Problem.build(SENSORS, [W(x) + shift for x in SENSORS], EPS, [[0, hi]] * 4, target)


def check(prob, tree, upper, lower=None, candidates=(W,)):
    return check_certificate(make_paving_certificate(prob, list(candidates), tree, upper, lower))


def test_single_inside_leaf():
    rep = check(problem(), INSIDE, F(2), F(2))
    assert rep.verdict is Verdict.VALID
    assert rep.details["certified_lower"] == "2" and rep.details["certified_upper"] == "2"


def test_split_tree_and_target_axis():
    tree = {"split": 1, "at": F(1, 2), "children": [INSIDE, {"split": 0, "at": 1,
            "children": [INSIDE, UNRESOLVED]}]}
    rep = check(problem(target=0), tree, F(2), F(2))
    assert rep.verdict is Verdict.VALID
    assert rep.details["leaves"] == {"inside": 2, "outside": 0, "unresolved": 1}


def test_unresolved_only_gives_prior_width_upper_bound():
    rep = check(problem(), UNRESOLVED, F(2))
    assert rep.verdict is Verdict.VALID
    assert rep.details["certified_lower"] is None
    assert check(problem(), UNRESOLVED, F(19, 10)).verdict is Verdict.INVALID


def test_all_outside_proves_empty_set():
    tree = {"split": 0, "at": 1, "children": [OUTSIDE, OUTSIDE]}
    rep = check(problem(shift=F(1, 100)), tree, F(0))
    assert rep.verdict is Verdict.VALID
    assert rep.details["compatible_set_empty"] is True


def test_mislabelled_leaves_are_invalid():
    assert check(problem(), OUTSIDE, F(2)).verdict is Verdict.INVALID
    assert check(problem(shift=F(1, 100)), INSIDE, F(2)).verdict is Verdict.INVALID


def test_claims_outside_certified_range_are_invalid():
    assert check(problem(), INSIDE, F(2), F(2) + F(1, 10**6)).verdict is Verdict.INVALID
    assert check(problem(), INSIDE, F(2) - F(1, 10**6), F(2)).verdict is Verdict.INVALID
    assert check(problem(), UNRESOLVED, F(2), F(0)).verdict is Verdict.INVALID  # no inside leaf
    assert check(problem(), INSIDE, F(3), F(1)).verdict is Verdict.VALID  # loose but true


@pytest.mark.parametrize("at", [0, 2, 3, -1])
def test_split_point_must_be_strictly_inside(at):
    tree = {"split": 0, "at": at, "children": [UNRESOLVED, UNRESOLVED]}
    assert check(problem(), tree, F(2)).verdict is Verdict.INVALID


def test_undecidable_leaf_is_inconclusive():
    rep = check(problem(hi=4), INSIDE, F(4), F(4))
    assert rep.verdict is Verdict.INCONCLUSIVE


def test_candidate_with_bad_boundary_is_invalid():
    rep = check(problem(), INSIDE, F(2), candidates=(W + Poly([F(1, 10**9)]),))
    assert rep.verdict is Verdict.INVALID


def test_shared_node_objects_and_deep_trees():
    # both children are the same Python object: parsing must not depend on object identity
    tree = {"split": 0, "at": 1, "children": [UNRESOLVED, UNRESOLVED]}
    rep = check(problem(), tree, F(2))
    assert rep.verdict is Verdict.VALID
    deep = UNRESOLVED
    lo, hi = F(0), F(2)
    for _ in range(150):
        mid = (lo + hi) / 2
        deep = {"split": 0, "at": mid, "children": [UNRESOLVED, deep]}
        lo = mid
    # built bottom-up, so the split points are not nested correctly: must be INVALID, not crash
    assert check(problem(), deep, F(2)).verdict is Verdict.INVALID


def test_correctly_nested_deep_tree():
    # descend toward theta_0 = 0: [0, 2] -> [0, 1] -> [0, 1/2] ...
    depth = 120
    tree = UNRESOLVED
    for level in reversed(range(depth)):
        tree = {"split": 0, "at": F(2, 2 ** (level + 1)), "children": [tree, UNRESOLVED]}
    rep = check(problem(), tree, F(2))
    assert rep.verdict is Verdict.VALID


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda d: d["paving"].update(p=0), "takes no candidate"),
        (lambda d: d["paving"].update(status="maybe"), "status"),
        (lambda d: d.update(candidates="x"), "candidates"),
        (lambda d: d["claim"].pop("upper"), "missing"),
        (lambda d: d["claim"].update(upper="-1"), "nonnegative"),
    ],
)
def test_malformed_paving(mutate, message):
    d = make_paving_certificate(problem(), [W], UNRESOLVED, F(2))
    mutate(d)
    with pytest.raises(CertificateError, match=message):
        parse_certificate(d)


def test_leaf_candidate_index_checked():
    d = make_paving_certificate(problem(), [W], {"status": "inside", "p": 1}, F(2))
    with pytest.raises(CertificateError, match="out of range"):
        parse_certificate(d)


def test_size_limits():
    d = make_paving_certificate(problem(), [W], UNRESOLVED, F(2))
    node = {"status": "unresolved"}
    for _ in range(MAX_PAVING_DEPTH + 1):
        node = {"split": 0, "at": "1", "children": [{"status": "unresolved"}, node]}
    d["paving"] = node
    with pytest.raises(CertificateError, match="deeper"):
        parse_certificate(d)
    # a complete binary tree of depth 18 (shared subtrees) has 2**19 - 1 nodes
    assert 2**19 - 1 > MAX_PAVING_NODES
    full = {"status": "unresolved"}
    for _ in range(18):
        full = {"split": 0, "at": "1", "children": [full, full]}
    d["paving"] = full
    with pytest.raises(CertificateError, match="more than"):
        parse_certificate(d)


def test_unresolved_leaf_rejects_explicit_null_candidate():
    d = make_paving_certificate(problem(), [W], UNRESOLVED, F(2))
    d["paving"]["p"] = None
    with pytest.raises(CertificateError, match="takes no candidate"):
        parse_certificate(d)


def test_typed_paving_validates_candidate_references_and_limits():
    """Regression (Codex review): a typed Paving with a dangling index crashed check_paving."""
    from twindex.certificate import Paving, PavingLeaf, PavingSplit

    with pytest.raises(CertificateError, match="out of range"):
        Paving((), PavingLeaf("inside", 0), None, F(4))
    with pytest.raises(CertificateError, match="out of range"):
        Paving((W,), PavingSplit(0, 1, PavingLeaf("unresolved", None), PavingLeaf("outside", 3)),
               None, F(4))
    node = PavingLeaf("unresolved", None)
    for _ in range(MAX_PAVING_DEPTH + 1):
        node = PavingSplit(0, 1, PavingLeaf("unresolved", None), node)
    with pytest.raises(CertificateError, match="deeper"):
        Paving((), node, None, F(4))


def test_typed_paving_counts_shared_subtrees_per_occurrence(monkeypatch):
    """Replay visits occurrences, so a DAG must not bypass the tree node budget."""
    import twindex.certificate as schema

    monkeypatch.setattr(schema, "MAX_PAVING_NODES", 7)
    node = schema.PavingLeaf("unresolved", None)
    for _ in range(2):
        node = schema.PavingSplit(0, 1, node, node)
    schema.Paving((), node, None, F(4))  # exactly seven node occurrences
    node = schema.PavingSplit(0, 1, node, node)
    with pytest.raises(CertificateError, match="more than 7 nodes"):
        schema.Paving((), node, None, F(4))
