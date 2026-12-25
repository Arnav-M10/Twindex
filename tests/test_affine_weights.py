"""Affine weights and graded envelopes (THEORY Theorem 17), in both checkers."""
import copy
import math
import random
from fractions import Fraction as F

import pytest

pytest.importorskip("scipy")

from twindex.checker import check_certificate  # noqa: E402
from twindex.ode import ODEModel, ODEProblem  # noqa: E402
from twindex.ode_bounds import make_certificate_bounds_ode  # noqa: E402
from twindex.quadratic import affine_exclusion, positive_definite, positive_on_cube  # noqa: E402
from twindex.search_limit import FloatModel, _exclude, best_fit, refute  # noqa: E402
from twindex_ref import check_certificate as reference  # noqa: E402
from twindex_ref.ode import certified_positive, determinant  # noqa: E402


def toy(gap):
    """Residuals 1 + t^2 - 4 n^2 +- n with n = p + q, t = p - q: smallest misfit one, at 0."""
    model = ODEModel(["u", "v"], ["p", "q"],
                     ["(p-q)**2 - 4*(p+q)**2 + (p+q) + 0*u", "(p-q)**2 - 4*(p+q)**2 - (p+q) + 0*v"],
                     ["0", "0"], {"u": "u", "v": "v"})
    side = (F(-1, 32), F(1, 32))
    return ODEProblem(model, [(1, "u", -1), (1, "v", -1)], 1 / (1 + F(gap)), [side, side])


def certificate(problem, box, candidate):
    cert = make_certificate_bounds_ode(problem, [candidate], {}, 0)
    del cert["paving"]
    cert.update(kind="box_ode", candidate=cert.pop("candidates")[0],
                box=[[str(a), str(b)] for a, b in box], claim={"status": "outside"})
    return cert


@pytest.fixture(scope="module", params=["1/1000", "1/100000000"])
def leaf(request):
    problem = toy(request.param)
    found, _ = _exclude(FloatModel(problem), problem.box, ((2, 2, 4, 50),))
    assert found is not None and any(any(row) for row in found.slopes)
    return certificate(problem, problem.box, found)


def verdicts(cert):
    second = [reference(cert, cells)["verdict"] for cells in (1, 32)]
    return check_certificate(cert).verdict.value, "VALID" if "VALID" in second else second[0]


def test_one_box_suffices_however_small_the_gap(leaf):
    assert verdicts(leaf) == ("VALID", "VALID")


def test_tampering_is_refused(leaf):
    def changed(edit):
        cert = copy.deepcopy(leaf)
        edit(cert)
        return verdicts(cert)

    def bound(c):
        c["problem"]["epsilon"] = "1"                  # now the centre fits

    def constant(c):
        c["candidate"]["slopes"] = [["0", "0"] for _ in c["candidate"]["slopes"]]

    def steep(c):
        c["candidate"]["slopes"] = [["9", "9"] for _ in c["candidate"]["slopes"]]

    def negative(c):
        c["candidate"]["relax"] = ["-1", "0"]

    def flipped(c):
        c["candidate"]["weights"] = [[i, a[1:] if a[0] == "-" else "-" + a]
                                     for i, a in c["candidate"]["weights"]]

    def flat(c):
        c["candidate"]["envelope"] = [[["0"], ["0"]] for _ in c["candidate"]["envelope"]]
    for edit in (bound, constant, steep, negative, flipped, flat):
        assert "VALID" not in changed(edit), edit.__name__

    def missing(c):
        del c["candidate"]["relax"]

    def short(c):
        c["candidate"]["slopes"] = c["candidate"]["slopes"][:1]
    for edit in (missing, short):
        assert set(changed(edit)) <= {"INVALID", "MALFORMED"}, edit.__name__


def test_higher_orders_must_be_covered_by_the_remainder():
    """A cubic term that the family omits belongs to the remainder, and must be bounded there."""
    model = ODEModel(["u"], ["p"], ["p**3 + p**2 + 0*u"], ["0"], {"u": "u"})
    problem = ODEProblem(model, [(1, "u", -1)], F(999, 1000), [(F(-1, 8), F(1, 8))])
    found, _ = _exclude(FloatModel(problem), problem.box, ((2, 2, 3, 40),))
    cert = certificate(problem, problem.box, found)
    assert verdicts(cert) == ("VALID", "VALID")
    cert["candidate"]["remainder"] = [[["1/1000000000"]] for _ in cert["candidate"]["remainder"]]
    assert "VALID" not in verdicts(cert)


@pytest.mark.parametrize("partial", [False, True])
def test_positivity_test_is_sound_and_the_two_versions_agree(partial):
    rng = random.Random(1)
    seen = {True: 0, False: 0}
    for _ in range(300):
        def q(k=6):
            return F(rng.randint(-k, k), 8)
        data = [(F(rng.choice((-3, 3))), (q(), q()), F(rng.randint(4, 24), 4),
                 {(1, 0): q(3), (0, 1): q(3), (2, 0): q(3), (1, 1): q(2)}, F(rng.randint(0, 1), 8))
                for _ in range(2)]
        relax = [F(rng.randint(0, 4), 4) for _ in range(2)]
        part = [(F(-1), F(1))] * 2
        if partial:
            part = [tuple(sorted(F(rng.randint(-4, 4), 4) for _ in range(2))) for _ in range(2)]
        ours = affine_exclusion(data, relax, part if partial else None)
        rows = {i: (r, F(0), [t[a] for a in ((1, 0), (0, 1), (2, 0), (1, 1))], g)
                for i, (_, _, r, t, g) in enumerate(data)}
        theirs = certified_positive({i: d[0] for i, d in enumerate(data)},
                                    {i: d[1] for i, d in enumerate(data)}, relax, rows,
                                    [(1, 0), (0, 1), (2, 0), (1, 1)], part)
        assert ours == theirs
        seen[ours] += 1
        if ours:
            for _ in range(40):
                x = [a + (b - a) * F(rng.randint(0, 8), 8) for a, b in part]
                total = sum((w + m[0] * x[0] + m[1] * x[1])
                            * (r + sum(c * x[0] ** a[0] * x[1] ** a[1] for a, c in t.items()))
                            - (abs(w) + abs(m[0]) + abs(m[1])) * g * max(map(abs, x)) ** 2
                            for w, m, r, t, g in data)
                assert total > 0
    assert min(seen.values()) > 5


def test_a_part_must_lie_in_the_cube():
    one = {(0,): F(1)}
    assert positive_on_cube(one, [F(1, 2)], F(0), [(F(0), F(1))])
    for part in ([(F(0), F(2))], [(F(1), F(0))], [], [(F(0), F(1))] * 2, [(float("nan"), F(1))]):
        assert not positive_on_cube(one, [F(1, 2)], F(0), part)
    # x + 1/8 is positive on [0, 1] and not on [-1, 1].
    line = {(0,): F(1, 8), (1,): F(1)}
    assert positive_on_cube(line, [F(1)], F(0), [(F(0), F(1))])
    assert not any(positive_on_cube(line, [F(k, 8)]) for k in range(17))


def test_definiteness():
    assert positive_definite([[F(2), F(1)], [F(1), F(1)]])
    assert not positive_definite([[F(1), F(1)], [F(1), F(1)]])
    assert determinant([[F(0), F(1, 2)], [F(1, 3), F(5)]]) == F(-1, 6)
    assert not positive_on_cube({(0,): F(1), (1,): F(2)}, [F(1)])
    assert positive_on_cube({(0,): F(2), (1,): F(-1)}, [F(1)])


def test_best_fit_of_a_small_problem():
    """dy/dt = -k y from 1, data off the curve: the smallest misfit is enclosed and proved."""
    model = ODEModel(["y"], ["k"], ["-k*y"], ["1"], {"y": "y"})
    problem = ODEProblem(model, [(1, "y", "1/2"), (2, "y", "2/5")], F(1, 10), [(F(1, 10), F(2))])
    out = best_fit(problem, digits=6, workers=1)
    # At the optimum e^-k - 1/2 = 2/5 - e^-2k, so e^-k = (sqrt(23/5) - 1) / 2.
    exact = 10 * ((4.6 ** .5 - 1) / 2 - .5)
    assert float(out.lower) < exact < float(out.upper) < exact * (1 + 2e-6)
    assert verdicts(out.refutation) == ("VALID", "VALID")
    assert verdicts(out.witness) == ("VALID", "VALID")
    assert check_certificate(out.refutation).details["empty"]


def test_a_better_fit_stops_the_search():
    model = ODEModel(["y"], ["k"], ["-k*y"], ["1"], {"y": "y"})
    problem = ODEProblem(model, [(1, "y", "1/2")], F(1, 100), [(F(1, 10), F(2))])
    out = refute(problem, workers=1, max_seconds=60)
    assert out.certificate is None and out.fit is not None


def test_command_line_proves_and_compares(tmp_path, capsys):
    """Decay to zero against decay to a free level, for data that level off."""
    import json

    from twindex.cli import main
    decay = {"states": ["y"], "params": ["k"], "rhs": ["-k*y"], "initial": ["1"],
             "observables": {"y": "y"}, "prior": {"k": ["1/10", "2"]}}
    level = {**decay, "params": ["k", "c"], "rhs": ["-k*(y - c)"],
             "prior": {"k": ["1/2", "2"], "c": ["1/5", "3/5"]}}
    for name, model in (("decay", decay), ("level", level)):
        (tmp_path / f"{name}.json").write_text(json.dumps(model))
    (tmp_path / "data.csv").write_text("t,observable,y\n1,y,0.6\n2,y,0.45\n3,y,0.42\n")
    files = [str(tmp_path / n) for n in ("decay.json", "data.csv", "level.json", "out")]
    assert main(["best-fit", *files[:2], "--versus", files[2], "--digits", "2", "--workers", "2",
                 "--quiet", "--output", files[3]]) == 0
    out = capsys.readouterr().out
    assert f"PROVED: {files[2]} fits these data better than {files[0]}" in out
    saved = [str(p) for p in sorted((tmp_path / "out").rglob("*.json.gz"))]
    assert len(saved) == 4
    assert main(["check", *saved]) == 0


def test_only_exact_numbers_are_accepted():
    """A NaN passes every comparison, so it must not reach the test (found by an audit)."""
    from twindex.ode import ODECandidate
    from twindex.ode_bounds import EnvelopeCandidate
    from twindex.poly import Poly
    piece = ((Poly.const(F(0)),),)
    base = ODECandidate((F(0), F(1)), piece, F(1))
    for bad in (float("nan"), 0.0, 1):
        assert not positive_on_cube({(0,): F(1)}, [bad])
        assert not positive_on_cube({(0,): bad}, [F(0)])
        for slopes, relax in ((((bad,),), (F(0),)), (((F(0),),), (bad,))):
            with pytest.raises(ValueError, match="Fractions"):
                EnvelopeCandidate(base, (((1,), piece),), piece, ((0, F(1)),), piece, slopes, relax)


def test_terms_of_high_order_that_cancel_at_the_edge():
    """x^4 - x^6 is at most 4/27 on [-1, 1], but larger than |x|^3 times that inside (audit)."""
    from twindex.ode import ODECandidate
    from twindex.ode_bounds import EnvelopeCandidate
    from twindex.poly import Poly
    model = ODEModel(["u"], ["p"], ["p**4 - p**6 - 149*p**2/1000 + 0*u"], ["0"], {"u": "u"})
    problem = ODEProblem(model, [(1, "u", F(1, 50))], F(1, 100), [(F(-1), F(1))])
    base = ODECandidate((F(0), F(1)), ((Poly.const(F(0)),),), F(1))
    candidate = EnvelopeCandidate(
        base, (((2,), ((Poly([F(0), F(-149, 1000)]),),)),), ((Poly([F(0), F(1, 10**6)]),),),
        ((0, F(-1)),), ((Poly([F(0), F(1485, 10000)]),),), ((F(0),),), (F(0),))
    assert "VALID" not in verdicts(certificate(problem, problem.box, candidate))


def test_blow_up_and_data_at_the_start_are_reported():
    model = ODEModel(["u"], ["p"], ["u**2*p"], ["1"], {"u": "u"})
    box = [(F(-1), F(40))]
    out = refute(ODEProblem(model, [(F(1, 2), "u", 1), (1, "u", 3)], F(1, 100), box),
                 max_seconds=5, max_boxes=20)
    assert out.certificate is None or check_certificate(out.certificate).details["empty"]
    with pytest.raises(ValueError, match="after t = 0"):
        best_fit(ODEProblem(model, [(0, "u", 1)], F(1), box))


def test_printed_limits_are_exact():
    from twindex.cli import _exact
    for text in ("24.84804", "0.72380529513", "300", "0"):
        assert _exact(F(text)) == text


def test_large_proofs_can_be_checked(tmp_path, monkeypatch, capsys, leaf):
    from twindex import certificate as limits
    from twindex.certificate_files import write_certificate_file
    from twindex.cli import main
    path = str(tmp_path / "leaf.json.gz")
    assert write_certificate_file(leaf, path) > 1000
    monkeypatch.setattr(limits, "MAX_CERTIFICATE_BYTES", 1000)
    assert main(["check", path]) == 1 and "larger than" in capsys.readouterr().out
    assert main(["check", "--max-megabytes", "1", path]) == 0
    assert limits.MAX_CERTIFICATE_BYTES == 1000


@pytest.mark.parametrize("gap", [1e-4, 1e-6, 1e-8])
def test_the_box_at_the_best_fit_does_not_shrink_with_the_gap(gap):
    """A preview on a coarse mesh must not reject a box so close to the best possible fit."""
    g = "(p-q)**2 - 4*(p+q)**2"
    model = ODEModel(["w", "u", "v"], ["p", "q"],
                     ["-6*w", f"6*w*(1 + {g} + (p+q))", f"6*w*(1 + {g} - (p+q))"],
                     ["1", "0", "0"], {"u": "u", "v": "v"})
    level = F((1 - math.exp(-6)) * (1 - gap))              # the smallest misfit is 1 - e^-6
    side = (F(-1, 32), F(1, 32))
    problem = ODEProblem(model, [(1, "u", 0), (1, "v", 0)], level, [side, side])
    found, _ = _exclude(FloatModel(problem), problem.box)
    assert found is not None
