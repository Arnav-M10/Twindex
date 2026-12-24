"""Affine weights and graded envelopes (THEORY Theorem 17), in both checkers."""
import copy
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


def test_positivity_test_is_sound_and_the_two_versions_agree():
    rng = random.Random(1)
    seen = {True: 0, False: 0}
    for _ in range(300):
        def q(k=6):
            return F(rng.randint(-k, k), 8)
        data = [(F(rng.choice((-3, 3))), (q(), q()), F(rng.randint(4, 24), 4),
                 {(1, 0): q(3), (0, 1): q(3), (2, 0): q(3), (1, 1): q(2)}, F(rng.randint(0, 1), 8))
                for _ in range(2)]
        relax = [F(rng.randint(0, 4), 4) for _ in range(2)]
        ours = affine_exclusion(data, relax)
        rows = {i: (r, F(0), [t[a] for a in ((1, 0), (0, 1), (2, 0), (1, 1))], g)
                for i, (_, _, r, t, g) in enumerate(data)}
        theirs = certified_positive({i: d[0] for i, d in enumerate(data)},
                                    {i: d[1] for i, d in enumerate(data)}, relax, rows,
                                    [(1, 0), (0, 1), (2, 0), (1, 1)])
        assert ours == theirs
        seen[ours] += 1
        if ours:
            for _ in range(40):
                x = [F(rng.randint(-8, 8), 8) for _ in range(2)]
                total = sum((w + m[0] * x[0] + m[1] * x[1])
                            * (r + sum(c * x[0] ** a[0] * x[1] ** a[1] for a, c in t.items()))
                            - (abs(w) + abs(m[0]) + abs(m[1])) * g * max(map(abs, x)) ** 2
                            for w, m, r, t, g in data)
                assert total > 0
    assert min(seen.values()) > 5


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


def test_printed_limits_are_exact():
    from twindex.cli import _exact
    for text in ("24.84804", "0.72380529513", "300", "0"):
        assert _exact(F(text)) == text
