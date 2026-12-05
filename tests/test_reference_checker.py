"""Differential evidence, with analytic oracles independent of both implementations."""

import ast
import copy
import json
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

from hypothesis import given, settings
from hypothesis import strategies as st

import twindex_ref as ref
from twindex.checker import check_certificate

ROOT = Path(__file__).resolve().parents[1]


def differential(cert, *, depth=6, cells=16):
    other = ref.check_certificate(cert, cells=cells)
    if other["verdict"] == "UNSUPPORTED":
        return other
    main = check_certificate(cert, depth=depth)
    assert {other["verdict"], main.verdict.value} != {"VALID", "INVALID"}, (cert, other, main)
    if cert.get("kind") == "paving" and "certified_upper" in main.details:
        assert other["certified_upper"] == Q(main.details["certified_upper"])
        lo = main.details["certified_lower"]
        assert other["certified_lower"] == (Q(lo) if lo is not None else None)
        assert other["leaves"] == main.details["leaves"]
    if other["verdict"] == main.verdict.value == "VALID":
        if cert["kind"] in ("witness", "pair"):
            refs = other.get("witnesses", [other])
            mains = main.details.get("witnesses", [main.to_dict()])
            for r, m in zip(refs, mains, strict=True):
                assert [row["deviation"] for row in r["sensors"]] == [
                    Q(row["deviation"]) for row in m["details"]["sensors"]]
            if cert["kind"] == "pair":
                assert other["actual_gap"] == Q(main.details["actual_gap"])
        elif cert["kind"] in ("witness_ode", "pair_ode"):
            refs = other.get("witnesses", [other])
            mains = main.details.get("witnesses", [main.to_dict()])
            for r, m in zip(refs, mains, strict=True):
                assert [row["deviation"] for row in r["measurements"]] == [
                    Q(row["deviation"]) for row in m["details"]["measurements"]]
            if cert["kind"] == "pair_ode":
                assert other["actual_gap"] == Q(main.details["actual_gap"])
        elif cert["kind"] == "paving_ode":
            assert other["upper"] == Q(main.details["upper"])
            assert other["outside_leaves"] == main.details["outside_leaves"]
            assert other["unresolved_leaves"] == main.details["unresolved_leaves"]
        elif cert["kind"] == "box":
            pass                      # verdict agreement is the claim; bounds differ
        elif cert["kind"] == "box_ode":
            assert other["excluded_by"] == main.details["excluded_by"]
        else:
            assert other["certified_upper"] == Q(main.details["certified_upper"])
            lo = main.details["certified_lower"]
            assert other["certified_lower"] == (Q(lo) if lo is not None else None)
            assert other["leaves"] == main.details["leaves"]
    return other


def zero_certificate(pair=False):
    return {"format": "twindex-certificate", "version": 2,
            "kind": "pair" if pair else "witness",
            "problem": {"sensors": ["1/2"], "data": ["0"], "epsilon": "1/4",
                        "box": [["0", "1"]], "model": {"coefficient_degree": 0,
                        "source": ["0"], "nonlinearity": [{"power": 3, "coefficient": "1"}]}},
            "witnesses": [{"theta": ["0"], "p": ["0"]}] * (2 if pair else 1),
            **({"claim": {"gap": "0"}} if pair else {})}


def test_no_production_imports():
    # AST check plus a subprocess import guard, including runtime/local imports.
    for path in (ROOT / "twindex_ref").glob("*.py"):
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                assert all(n.name.split(".")[0] != "twindex" for n in node.names)
            if isinstance(node, ast.ImportFrom):
                assert (node.module or "").split(".")[0] != "twindex"
    script = '''
import sys
class Guard:
    def find_spec(self, fullname, *args):
        if fullname == 'twindex' or fullname.startswith('twindex.'):
            raise AssertionError(fullname)
sys.meta_path.insert(0, Guard())
import twindex_ref
assert twindex_ref.check_certificate(CERT)['verdict'] == 'VALID'
'''.replace("CERT", repr(zero_certificate()))
    subprocess.run([sys.executable, "-S", "-c", script], check=True, cwd=ROOT)


def test_shipped_and_adversarial():
    paths = sorted(set((ROOT / "examples").rglob("*.json")) |
                   set((ROOT / "twindex/data").rglob("*.json")) |
                   set((ROOT / "benchmarks/frozen").rglob("*.json")))
    if os.environ.get("TWINDEX_REF_STUDIES"):
        paths += sorted((ROOT / "studies/results").rglob("*.json"))
    counts = {}
    for path in paths:
        cert = json.loads(path.read_text())
        if isinstance(cert, dict) and cert.get("format") == "twindex-certificate":
            archive = path.is_relative_to(ROOT / "studies/results")
            result = differential(cert, depth=0 if archive else 6, cells=1 if archive else 16)
            counts[result["verdict"]] = counts.get(result["verdict"], 0) + 1
    corpus = json.loads((ROOT / "tests/adversarial/corpus.json").read_text())
    for row in corpus:
        differential(row["certificate"])
    assert counts.get("VALID", 0) >= 4
    print("reference shipped verdict counts:", counts, "corpus rows:", len(corpus))


@settings(max_examples=int(os.environ.get("TWINDEX_REF_EXAMPLES", "200")), deadline=None,
          derandomize=True)
@given(a=st.integers(-4, 4), b=st.integers(-4, 4), theta=st.integers(0, 4),
       data=st.integers(-10, 10), eps=st.integers(1, 12),
       pair=st.booleans(), mutation=st.integers(0, 8))
def test_generated(a, b, theta, data, eps, pair, mutation):
    cert = zero_certificate(pair)
    pr = cert["problem"]
    pr["box"] = [["0", "4"]]
    pr["data"], pr["epsilon"] = [str(Q(data, 8))], str(Q(eps, 8))
    # p=x(1-x)(a+b*x), nonzero residuals and cancellation included.
    p = ["0", str(a), str(b-a), str(-b)]
    cert["witnesses"] = [{"theta": [str(theta)], "p": p} for _ in cert["witnesses"]]
    if pair:
        cert["witnesses"][1]["theta"] = [str(4-theta)]
        cert["claim"]["gap"] = str(abs(4-2*theta))
    if mutation == 1:
        cert["witnesses"][0]["p"] = ["1"]
    elif mutation == 2:
        pr["target"] = True
    elif mutation == 3:
        cert["unexpected"] = "ignored?"
    elif mutation == 4:
        cert["witnesses"][0]["theta"] = ["5"]
    elif mutation == 5:
        pr["model"]["nonlinearity"][0]["power"] = 2
    elif mutation == 6:
        cert["witnesses"][0]["p"][0] = 0.0
    elif mutation == 7 and pair:
        cert["claim"]["gap"] = "100"
    elif mutation == 8:
        pr["model"]["source"] = [str(-2*a), str(6*(a-b)), str(12*b)]
    result = differential(cert)
    reports = result.get("witnesses", [result])
    for r in reports:
        if "residual" in r:
            # Independent point evaluation of -p'' + theta*p^3 - source.
            source = [Q(v) for v in pr["model"]["source"]]
            for j in range(17):
                x = Q(j, 16)
                px = x*(1-x)*(a+b*x)
                rtrue = -2*(b-a)+6*b*x + r["theta"][0]*px**3
                rtrue -= sum((c*x**i for i, c in enumerate(source)), Q(0))
                assert abs(rtrue) <= r["rho"]
                assert ref.evaluate(r["residual"], x) == rtrue


def test_analytic_sup_and_exact_noise_boundary():
    # rho is exactly one for x^2 on [0,1]. Interior extrema of x(1-x).
    assert ref.sup_bound({2: Q(1)}) == 1
    assert Q(1, 4) <= ref.sup_bound({1: Q(1), 2: Q(-1)})
    for deviation, expected in (("1/4", "VALID"), ("251/1000", "INVALID")):
        cert = zero_certificate()
        cert["problem"]["data"] = [deviation]
        assert differential(cert)["verdict"] == expected


def test_paving_coverage_and_hull():
    cert = zero_certificate()
    cert.pop("witnesses")
    cert.update(kind="paving", candidates=[["0"]], claim={"upper": "1/2"},
                paving={"split": 0, "at": "1/2", "children": [
                    {"status": "inside", "p": 0}, {"status": "outside", "p": 0}]})
    # Right leaf is a false exclusion of the exact zero solution.
    assert differential(cert)["verdict"] == "INVALID"
    cert["paving"]["children"][1] = {"status": "unresolved"}
    cert["claim"] = {"upper": "1", "lower": "1/2"}
    result = differential(cert)
    assert result["verdict"] == "VALID" and result["hull"] == (0, 1)
    for change in ("endpoint", "missing_child", "bool_axis", "candidate", "false_upper"):
        bad = copy.deepcopy(cert)
        if change == "endpoint":
            bad["paving"]["at"] = "1"
        elif change == "missing_child":
            bad["paving"]["children"].pop()
        elif change == "bool_axis":
            bad["paving"]["split"] = False
        elif change == "candidate":
            bad["paving"]["children"][0]["p"] = 10
        else:
            bad["claim"]["upper"] = "1/2"
        assert differential(bad)["verdict"] == "INVALID"


@settings(max_examples=100, deadline=None, derandomize=True)
@given(a=st.integers(-10, 10), b=st.integers(-10, 10), c=st.integers(-10, 10),
       cells=st.integers(1, 32))
def test_sup_bound_covers_exact_quadratic_extrema(a, b, c, cells):
    p = {0: Q(a), 1: Q(b), 2: Q(c)}
    values = [abs(Q(a)), abs(Q(a+b+c))]
    if c and 0 <= Q(-b, 2*c) <= 1:
        x = Q(-b, 2*c)
        values.append(abs(a + b*x + c*x*x))
    assert ref.sup_bound(p, cells) >= max(values)


def test_nonzero_residual_and_affine_boundary():
    cert = zero_certificate()
    # Exact solution x(1-x) with q=0, source=2; candidate scaled by 1/2.
    cert['problem']['model']['source'] = ['2']
    cert['problem']['data'] = ['1/4']
    cert['witnesses'][0]['p'] = ['0', '1/2', '-1/2']
    result = differential(cert)
    assert result['verdict'] == 'VALID'
    assert result['rho'] == 1
    assert result['sensors'][0]['deviation'] == Q(1, 8)
    # Nonzero Dirichlet values and exact affine solution.
    cert['problem']['model'].update(source=['0'], boundary=['1', '2'])
    cert['problem']['data'] = ['3/2']
    cert['witnesses'][0]['p'] = ['1', '1']
    assert differential(cert)['verdict'] == 'VALID'


@settings(max_examples=100, deadline=None, derandomize=True)
@given(n=st.integers(-1000, 1000), d=st.integers(1, 1000), e=st.integers(-20, 20))
def test_rational_parser_equivalents(n, d, e):
    assert ref.rational(f' {n}/{d} ') == Q(n, d)
    assert ref.rational(f'{n}e{e}') == Q(n) * Q(10)**e
    assert ref.rational(f'{n}.125') == Q(abs(n)*1000+125, 1000) * (-1 if n < 0 else 1)


@settings(max_examples=150, deadline=None, derandomize=True)
@given(split=st.integers(1, 31), axis=st.integers(0, 1), target=st.integers(0, 1),
       outside=st.booleans(), unresolved=st.booleans(), degenerate=st.booleans())
def test_generated_paving_geometry(split, axis, target, outside, unresolved, degenerate):
    cert = zero_certificate()
    cert.pop('witnesses')
    pr = cert['problem']
    pr['box'] = [['0', '1'], ['0', '1']]
    if degenerate:
        pr['box'][1-axis] = ['0', '0']
    pr['target'] = target
    pr['model']['coefficient_degree'] = 1
    if outside:
        pr['data'] = ['1']
    status = 'outside' if outside else 'inside'
    children = [{'status': status, 'p': 0},
                {'status': 'unresolved'} if unresolved else {'status': status, 'p': 0}]
    at = Q(split, 32)
    width = Q(0) if (degenerate and target != axis) or (outside and not unresolved) else (
        1-at if outside and target == axis else Q(1))
    cert.update(kind='paving', candidates=[['0']], claim={'upper': str(width)},
                paving={'split': axis, 'at': str(at), 'children': children})
    result = differential(cert)
    assert result['verdict'] == 'VALID'
    assert result['certified_upper'] == width
    bad = copy.deepcopy(cert)
    bad['paving']['children'][0]['p'] = True
    assert differential(bad)['verdict'] == 'INVALID'


def test_version_requires_json_integer():
    # Differential discovery: tuple membership formerly accepted 2.0 == 2.
    for version in (2.0, True, '2', None):
        cert = zero_certificate()
        cert['version'] = version
        assert differential(cert)['verdict'] == 'INVALID'


def test_legacy_version_one_model():
    cert = zero_certificate()
    cert['version'] = 1
    cert['problem'].pop('model')
    cert['problem']['box'] = [['0', '1']] * 4
    cert['problem']['data'] = ['1/8']
    cert['witnesses'] = [{'theta': ['0'] * 4, 'p': ['0', '1/2', '-1/2']}]
    report = differential(cert)
    assert report['verdict'] == 'VALID' and report['rho'] == 0


# -- polynomial ODE reference (Theorem 11) -------------------------------------------------
def decay_certificate(a=Q(1, 2), segments=2, degree=8, pair=False, delta="1/1000",
                      noise=Q(1, 100), offset=Q(0)):
    """u' = -a u, u(0) = 1, observed at t = 1/2 and 1; Taylor candidates per segment."""
    h = Q(1, segments)

    def candidate(rate):
        pieces, start = [], Q(1)
        for _ in range(segments):
            coeffs, term = [], start
            for j in range(degree + 1):
                coeffs.append(term)
                term = term * (-rate * h) / (j + 1)
            pieces.append([[str(c) for c in coeffs]])
            start = sum(coeffs, Q(0))
        return pieces

    rates = [a, a + Q(1, 1000)] if pair else [a]
    witnesses = [{"theta": [str(r)], "breaks": [str(h * k) for k in range(segments + 1)],
                  "pieces": candidate(r), "delta": delta} for r in rates]
    # Data: exact Taylor value of exp(-a t) to high order, plus an offset.
    def truth(t):
        return sum((Q(-a * t) ** j / Q(__import__("math").factorial(j)) for j in range(40)),
                   Q(0))
    cert = {"format": "twindex-certificate", "version": 2,
            "kind": "pair_ode" if pair else "witness_ode",
            "problem": {"model": {"states": ["u"], "params": ["a"], "rhs": ["-a*u"],
                                  "initial": ["1"], "observables": {"u": "u"}},
                        "measurements": [[str(t), "u", str(truth(t) + offset)]
                                         for t in (Q(1, 2), Q(1))],
                        "epsilon": str(noise), "box": [["0", "2"]]},
            "witnesses": witnesses}
    if pair:
        cert["claim"] = {"gap": "1/1000"}
    return cert


def test_ode_reference_decay_and_analytic_enclosure():
    cert = decay_certificate()
    result = differential(cert)
    assert result["verdict"] == "VALID"
    # Analytic oracle: the data are exp(-t/2) to within 1e-30 (40 Taylor terms),
    # so |candidate - true solution| ~ deviation must lie inside the certified bound.
    # A wrong sign or a dropped term in the propagation would break this.
    for row in result["measurements"]:
        assert 0 < row["deviation"] <= row["error_bound"] + Q(1, 10**30)
    # A deliberately poor candidate (degree 2) is still enclosed by its own bound.
    coarse = differential(decay_certificate(degree=2, delta="1/10", noise=Q(1, 10)))
    for row in coarse["measurements"]:
        assert row["deviation"] <= row["error_bound"] + Q(1, 10**30)
    for seg in result["segments"]:
        assert seg["mu"] <= Q(-1, 2) + Q(1, 100)      # dissipative: mu ~ -a
    assert differential(decay_certificate(offset=Q(1, 50)))["verdict"] == "INVALID"


def test_ode_reference_mutations_are_rejected():
    base = decay_certificate(pair=True)
    assert differential(base)["verdict"] == "VALID"
    mutations = {
        "gap": lambda c: c["claim"].update(gap="1/999"),
        "box": lambda c: c["witnesses"][0].update(theta=["3"]),
        "short": lambda c: c["witnesses"][0].update(breaks=["0", "1/4", "1/2"]),
        "delta": lambda c: c["witnesses"][0].update(delta="0"),
        "version": lambda c: c.update(version=2.0),
        "extra": lambda c: c.update(extra=1),
        "target": lambda c: c["problem"].update(target=True),
        "observable": lambda c: c["problem"]["measurements"][0].__setitem__(1, "v"),
        "float": lambda c: c["problem"].update(epsilon=0.01),
        "noise": lambda c: c["problem"].update(noise=["1/100"]),
        "scales": lambda c: c["witnesses"][0].update(scales=["0"]),
        "affine": lambda c: c["problem"]["model"].update(observables={"u": "u*u"}),
    }
    for name, mutate in mutations.items():
        bad = copy.deepcopy(base)
        mutate(bad)
        assert differential(bad)["verdict"] == "INVALID", name


def test_ode_reference_scope_is_explicit():
    cert = decay_certificate()
    for rhs in ("-a*log(u)", "-a*u**0.5", "-a*abs(u)", "-a*u**(1+1)", "-a*u if u else 0"):
        outside = copy.deepcopy(cert)
        outside["problem"]["model"]["rhs"] = [rhs]
        assert ref.check_certificate(outside)["verdict"] == "UNSUPPORTED", rhs
    for rhs in ("-a*exp(u)", "-a*sin(t)*cos(u)"):
        lifted = copy.deepcopy(cert)
        lifted["problem"]["model"]["rhs"] = [rhs]
        # Lifted models are in scope; this witness lacks the auxiliary states.
        assert differential(lifted)["verdict"] == "INVALID", rhs
    for rhs in ("-a*u/(1+u)", "-a*u**-1"):
        # Rational: one polynomial per user state selects Theorem 13 (THEORY 7.5).
        # The decay candidate does not solve these models, so nothing is proved.
        direct = copy.deepcopy(cert)
        direct["problem"]["model"]["rhs"] = [rhs]
        assert differential(direct)["verdict"] == "INCONCLUSIVE", rhs
    # Same polynomial in a different spelling parses to the same field.
    spelled = copy.deepcopy(cert)
    spelled["problem"]["model"]["rhs"] = ["-(a*u) + 0*u**2 + (2*a*u - 2*a*u)/7"]
    assert differential(spelled)["verdict"] == "VALID"


@settings(max_examples=int(os.environ.get("TWINDEX_REF_EXAMPLES", "200")) // 4, deadline=None,
          derandomize=True)
@given(a=st.integers(0, 16), segments=st.integers(1, 4), degree=st.integers(1, 10),
       noise=st.integers(1, 40), offset=st.integers(-40, 40), pair=st.booleans(),
       delta=st.sampled_from(["1/10", "1/1000", "1/100000"]))
def test_generated_ode(a, segments, degree, noise, offset, pair, delta):
    """Low-degree candidates, tight and loose tubes, data on and off the boundary."""
    cert = decay_certificate(Q(a, 8), segments, degree, pair, delta, Q(noise, 1000),
                             Q(offset, 1000))
    result = differential(cert)
    assert result["verdict"] in ("VALID", "INVALID", "INCONCLUSIVE")


E_60 = Q("2.718281828459045235360287471352662497757247093699959574966967")


def test_reference_series_enclosures():
    import math

    from twindex_ref import ode
    lo, hi = ode.exp_bounds(Q(1))
    assert lo <= E_60 - Q(1, 10**59) and E_60 + Q(1, 10**59) <= hi and hi - lo < Q(1, 10**50)
    assert ode.exp_bounds(Q(0)) == (1, 1)
    for x in [Q(k, 7) for k in range(-64 * 7, 64 * 7 + 1, 37)]:
        lo, hi = ode.exp_bounds(x)
        assert lo <= hi and hi - lo <= max(hi * Q(1, 10**25), Q(1, 2**180))
        assert abs(float(lo) / math.exp(float(x)) - 1) < 1e-12
    for x in [Q(k, 9) for k in range(-180, 181, 7)]:
        s, c = ode.trig_bounds(x, "sin"), ode.trig_bounds(x, "cos")
        assert s[1] - s[0] < Q(1, 10**50) and c[1] - c[0] < Q(1, 10**50)
        assert abs(float(s[0]) - math.sin(float(x))) < 1e-12
        assert abs(float(c[0]) - math.cos(float(x))) < 1e-12
        # Pythagoras holds inside the enclosures.
        def square(iv):
            lo, hi = iv
            return (Q(0) if lo <= 0 <= hi else min(lo * lo, hi * hi)), max(lo * lo, hi * hi)
        sq, cq = square(s), square(c)
        assert sq[0] + cq[0] <= 1 <= sq[1] + cq[1]


def lifted_decay(form, a=Q(1, 2)):
    """The decay problem written with a lifted right-hand side; the solution is unchanged."""
    from twindex_ref import ode
    cert = decay_certificate(a)
    model, wit = cert["problem"]["model"], cert["witnesses"][0]
    if form == "reciprocal":         # u' = -u/b with b = 1/a: a derived constant
        model.update(params=["b"], rhs=["-u/b"])
        wit["theta"] = [str(1 / a)]
    elif form == "exp":              # u' = -exp(c)*u, exp(c) = 1/2: a constant aux state
        assert a == Q(1, 2)
        c = Q("-0.693147180559945309417232121458176568075500134360255254120680")  # log(1/2)
        model.update(params=["c"], rhs=["-exp(c)*u"])
        cert["problem"]["box"] = [["-2", "2"]]
        lo, hi = ode.exp_bounds(c)
        assert abs((lo + hi) / 2 - a) < Q(1, 10**50)
        wit["theta"] = [str(c)]
        # The decay candidate at rate 1/2 is within 1e-50 of the one at exp(c).
        for seg in wit["pieces"]:
            seg.append([str((lo + hi) / 2)])
    elif form == "rational":         # u' = -a*u*(1+u)/(1+u): reciprocal of a state
        model.update(rhs=["-a*u*(1+u)/(1+u)"])
        for seg in wit["pieces"]:     # crude constant candidate for 1/(1+u) per segment
            seg.append([str(1 / (1 + Q(seg[0][0])))])
        wit["delta"] = "1/10"
        cert["problem"]["epsilon"] = "1/2"
    return cert


def test_lifted_reference_agrees_on_rewritten_models():
    for form in ("reciprocal", "exp"):
        result = differential(lifted_decay(form))
        assert result["verdict"] == "VALID", form
        for row in result["measurements"]:
            assert row["deviation"] <= row["error_bound"] + Q(1, 10**30)
    # A crude constant candidate for 1/(1+u): the reference must not contradict
    # production, whatever each decides.
    assert differential(lifted_decay("rational"))["verdict"] in (
        "VALID", "INCONCLUSIVE", "INVALID")
    bad = lifted_decay("exp")
    bad["witnesses"][0]["pieces"][0][1] = ["1"]      # wrong exp(c) on the first segment
    assert differential(bad)["verdict"] != "VALID"
    zero = lifted_decay("reciprocal")
    zero["witnesses"][0]["theta"] = ["0"]            # u' = -u/0: undefined model
    assert differential(zero)["verdict"] == "INVALID"


def ramp_box(lo, hi, y, eps):
    """u' = a, u(0) = 0, one datum at t = 1; candidate u = c t with c the box centre.

    The candidate's residual is |c - a| <= r = (hi - lo)/2 and the Jacobian is 0, so
    the certified error at t = 1 is exactly r. The box is excluded iff it lies
    strictly outside [y - eps, y + eps] (analytic oracle, no implementation used).
    """
    c, r = (lo + hi) / 2, (hi - lo) / 2
    return {"format": "twindex-certificate", "version": 2, "kind": "box_ode",
            "problem": {"model": {"states": ["u"], "params": ["a"], "rhs": ["a"],
                                  "initial": ["0"], "observables": {"u": "u"}},
                        "measurements": [["1", "u", str(y)]], "epsilon": str(eps),
                        "box": [["-16", "16"]], "target": 0},
            "box": [[str(lo), str(hi)]], "claim": {"status": "outside"},
            "candidate": {"breaks": ["0", "1"], "pieces": [[["0", str(c)]]],
                          "delta": str(r + 1), "scales": ["1"]}}


@settings(max_examples=int(os.environ.get("TWINDEX_REF_EXAMPLES", "200")), deadline=None,
          derandomize=True)
@given(lo=st.integers(-32, 32), width=st.integers(0, 16), y=st.integers(-32, 32),
       eps=st.integers(1, 8))
def test_box_ode_reference_matches_analytic_exclusion(lo, width, y, eps):
    lo, hi, y, eps = Q(lo, 4), Q(lo + width, 4), Q(y, 4), Q(eps, 8)
    result = differential(ramp_box(lo, hi, y, eps))
    excluded = lo > y + eps or hi < y - eps
    assert result["verdict"] == ("VALID" if excluded else "INCONCLUSIVE")


def test_paving_ode_reference_replays_and_rejects_mutations():
    base = json.loads((ROOT / "examples/study/ode/decay_localization_upper.json").read_text())
    result = differential(base)
    assert result["verdict"] == "VALID" and result["upper"] == Q(7, 16)
    first_outside = base["paving"]
    while "split" in first_outside:
        first_outside = first_outside["children"][0]
    assert first_outside["status"] == "outside"

    def mutate(edit):
        cert = copy.deepcopy(base)
        edit(cert)
        return differential(cert)["verdict"]

    def leaf(cert):
        node = cert["paving"]
        while "split" in node:
            node = node["children"][0]
        return node

    # False claims and broken geometry are INVALID in both checkers.
    assert mutate(lambda c: c["claim"].update(upper="7/17")) == "INVALID"
    assert mutate(lambda c: c["paving"].update(at="9")) == "INVALID"
    assert mutate(lambda c: c["paving"]["children"].pop()) == "INVALID"
    assert mutate(lambda c: leaf(c).update(candidate=len(c["candidates"]))) == "INVALID"
    assert mutate(lambda c: leaf(c).update(status="inside")) == "INVALID"
    # A wrong candidate or a moved datum can only make an exclusion fail.
    assert mutate(lambda c: c["candidates"][leaf(c)["candidate"]]["pieces"][0][0]
                  .__setitem__(0, "3")) == "INCONCLUSIVE"
    assert mutate(lambda c: c["problem"]["measurements"][0].__setitem__(2, "1/8")) \
        == "INCONCLUSIVE"
    # Dropping an exclusion to "unresolved" stays VALID only if the hull still fits.
    widened = copy.deepcopy(base)
    leaf(widened).clear()
    leaf(widened)["status"] = "unresolved"
    result = differential(widened)
    assert result["verdict"] == "INVALID" and result.get("upper") is None


def test_box_ode_reference_vanishing_denominator_is_undecided():
    cert = ramp_box(Q(0), Q(0), Q(1000), Q(1, 10))
    cert["problem"]["model"]["rhs"] = ["1/a"]
    # 1/a is undefined on the whole box: no exclusion proof, but not a false claim.
    assert differential(cert)["verdict"] == "INCONCLUSIVE"
    cert["box"] = [["-1", "1"]]
    assert differential(cert)["verdict"] == "INCONCLUSIVE"


@settings(max_examples=int(os.environ.get("TWINDEX_REF_EXAMPLES", "200")), deadline=None,
          derandomize=True)
@given(a=st.integers(-4, 4), b=st.integers(-4, 4), centre=st.integers(0, 8),
       half=st.integers(0, 4), data=st.integers(-10, 10), eps=st.integers(1, 12),
       inside=st.booleans(), corners=st.booleans(), source=st.integers(-2, 2))
def test_generated_box(a, b, centre, half, data, eps, inside, corners, source):
    cert = zero_certificate()
    cert.pop("witnesses")
    pr = cert["problem"]
    pr["box"] = [["0", "4"]]
    pr["data"], pr["epsilon"] = [str(Q(data, 8))], str(Q(eps, 8))
    pr["model"]["source"] = [str(source)]
    c, h = Q(centre, 2), min(Q(half, 4), Q(centre, 2), 4 - Q(centre, 2))
    p = ["0", str(a), str(b - a), str(-b)]
    box = {"center": [str(c)], "half_width": [str(h)]}
    if corners:
        box["corners"] = [p, ["0", str(a + 1), str(b - a - 1), str(-b)]]
    else:
        box["p"] = p
    cert.update(kind="box", box=box, claim={"status": "inside" if inside else "outside"})
    result = differential(cert)
    if source < 0 and corners:
        # Theorem 6 needs g >= 0; a negative constant source is disproved.
        assert result["verdict"] == "INVALID"


def test_box_reference_replays_and_rejects_mutations():
    for name in ("box_inside", "box_outside"):
        base = json.loads((ROOT / f"examples/{name}.json").read_text())
        assert differential(base)["verdict"] == "VALID"
        flipped = copy.deepcopy(base)
        other = "outside" if name == "box_inside" else "inside"
        flipped["claim"]["status"] = other
        assert differential(flipped)["verdict"] in ("INVALID", "INCONCLUSIVE")
        for edit in (lambda c: c["box"].update(half_width=["-1"] * 4),
                     lambda c: c["box"].update(center=["1000"] * 4),
                     lambda c: c["box"].update(corners=[c["box"]["p"]] * 2),
                     lambda c: c["box"].pop("p"),
                     lambda c: c["box"].update(p=["1"]),
                     lambda c: c["claim"].update(status="maybe")):
            cert = copy.deepcopy(base)
            edit(cert)
            assert differential(cert)["verdict"] == "INVALID"
    assert differential(json.loads((ROOT / "examples/box_inside.json").read_text()),
                        cells=1)["verdict"] in ("VALID", "INCONCLUSIVE")


# -- direct rational tubes (THEORY 7.5, Theorem 13) -------------------------------------
HAND_RHS = "-k*x/(x + 1/200)"       # x + ln(x)/200 = 1 - t; D = x + 1/200 is small late


def rational_witness(model, theta, times, eps, box, obs, *, data=None, **fit):
    """A production-generated witness_ode for ``model``; data from production's simulator."""
    from twindex.ode import ODEProblem, make_certificate_ode
    from twindex.solver_ode import fit_witness_ode, simulate

    times = [Q(t) for t in times]
    if data is None:
        dense = simulate(model, theta, max(times))
        col = list(model.user_states).index(obs)
        data = [Q(f"{dense(float(t))[col]:.6f}") for t in times]
    problem = ODEProblem(model, tuple((t, obs, y) for t, y in zip(times, data, strict=True)),
                         Q(eps), tuple((Q(a), Q(b)) for a, b in box))
    cand, _ = fit_witness_ode(problem, theta, **fit)
    return problem, cand, make_certificate_ode(problem, [(theta, cand)])


def rational_models():
    from twindex.identify import read_ode_model
    from twindex.ode import ODEModel
    tpl = ROOT / "examples/ode_templates"
    return {
        "michaelis_menten": (read_ode_model(tpl / "michaelis_menten.json"), ("1", "5"),
                             [0, 1, 2, 3, 4], "1/500", [("1/10", "4"), ("1", "20")], "S", {}),
        "hill": (read_ode_model(tpl / "hill_repression.json"), ("4", "1"),
                 ["0", "1/2", "1", "3/2", "2"], "1/100", [("1", "10"), ("1/4", "4")], "p",
                 dict(segments=4, degree=12, max_segments=32, max_degree=18)),
        "holling": (read_ode_model(tpl / "predator_prey_holling.json"), ("2", "1"),
                    [1, 2, 3], "1/100", [("1", "4"), ("1/2", "2")], "N", {}),
        "hand": (ODEModel(["x"], ["k"], [HAND_RHS], ["1"]), ("1",), ["1/2", "1"], "1/100",
                 [("0", "2")], "x", {}),
        "negative_denominator": (ODEModel(["x"], ["k"], ["k*x/(-x - 1/10)"], ["1"]), ("1",),
                                 ["1/2", "1"], "1/100", [("0", "2")], "x", {}),
    }


def test_direct_rational_reference_agrees_with_production():
    for name, (model, theta, times, eps, box, obs, fit) in rational_models().items():
        _, cand, cert = rational_witness(model, theta, times, eps, box, obs, **fit)
        # Rational mode: one polynomial per user state, fewer than the lifted count.
        assert len(cand.pieces[0]) == len(model.user_states) < len(model.states), name
        assert check_certificate(cert).verdict.value == "VALID", name
        from twindex_ref import ode
        assert ode.direct_mode(ode.load_problem(cert["problem"]), cert["witnesses"][0]), name
        result = differential(cert)                  # also compares exact deviations
        assert result["verdict"] == "VALID", name
        for row in result["measurements"]:
            assert row["deviation"] + row["error_bound"] <= Q(eps)


def test_direct_rational_analytic_enclosure():
    """x' = -x/(x + 1/200), x(0) = 1 has x + ln(x)/200 = 1 - t (no implementation used).

    Data set to the true solution (bisection to 1e-15): each deviation |p - x| must
    lie inside the certified bound, up to the bisection error.
    """
    import math
    model, theta, times, _, box, obs, _ = rational_models()["hand"]

    def truth(t):
        lo, hi = 1e-6, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if mid + math.log(mid) / 200 < 1 - t else (lo, mid)
        return Q(lo)
    data = [truth(float(Q(t))) for t in times]
    _, _, cert = rational_witness(model, theta, times, "1/100", box, obs, data=data)
    result = differential(cert)
    assert result["verdict"] == "VALID"
    for row in result["measurements"]:
        assert row["deviation"] <= row["error_bound"] + Q(1, 10**14)
        assert row["error_bound"] < Q(1, 10**6)


def test_direct_rational_reference_mutations():
    model, theta, times, eps, box, obs, fit = rational_models()["michaelis_menten"]
    _, _, base = rational_witness(model, theta, times, eps, box, obs, **fit)
    hand = rational_witness(*rational_models()["hand"][:6])[2]
    for cert in (base, hand):
        far = copy.deepcopy(cert)
        far["problem"]["measurements"][-1][2] = str(Q(far["problem"]["measurements"][-1][2]) + 1)
        assert differential(far)["verdict"] == "INVALID"
        tiny = copy.deepcopy(cert)
        tiny["witnesses"][0]["delta"] = "1/" + "1" + "0" * 30
        assert differential(tiny)["verdict"] != "VALID"
        coef = copy.deepcopy(cert)
        piece = coef["witnesses"][0]["pieces"][len(coef["witnesses"][0]["pieces"]) // 2][0]
        piece[1] = str(Q(piece[1]) * Q(11, 10) + Q(1, 100))
        assert differential(coef)["verdict"] != "VALID"
        start = copy.deepcopy(cert)
        start["witnesses"][0]["pieces"][0][0][0] = str(Q(start["witnesses"][0]["pieces"][0][0][0])
                                                       + Q(1, 1000))
        assert differential(start)["verdict"] != "VALID"
    # Denominators that vanish on the tube: undecided, never VALID or INVALID.
    for rhs, initial in (("k*(x - 1/2)/(x - 1/2)", "0"),     # x = t crosses x = 1/2
                         ("k/(1 - x)", "0"),                 # blow-up at t = 1/2
                         (HAND_RHS + " + 0/(x - 1/50)", "1")):  # x reaches 1/50 near t = 1
        cert = copy.deepcopy(hand)
        cert["problem"]["model"].update(rhs=[rhs], initial=[initial])
        if initial == "0":
            cert["witnesses"][0].update(breaks=["0", "1"], pieces=[[["0", "1"]]])
        assert differential(cert)["verdict"] == "INCONCLUSIVE", rhs
    # A parameter-only denominator that is zero at theta: undefined model, not VALID.
    zero = copy.deepcopy(hand)
    zero["problem"]["model"]["rhs"] = ["-k*x/(x + 1/(k - 1))"]
    zero["witnesses"][0]["theta"] = ["1"]
    assert differential(zero)["verdict"] != "VALID"


def test_direct_rational_pair_and_lifted_mode_still_replay():
    from twindex.ode import make_certificate_ode
    from twindex.solver_ode import fit_witness_ode
    from twindex_ref import ode
    model, theta, times, eps, box, obs, _ = rational_models()["michaelis_menten"]
    problem, cand, _ = rational_witness(model, theta, times, eps, box, obs)
    other = ("201/200", "201/40")
    cand2, _ = fit_witness_ode(problem, other)
    assert len(cand2.pieces[0]) == 1
    pair = make_certificate_ode(problem, [(theta, cand), (other, cand2)], gap="1/200")
    assert differential(pair)["verdict"] == "VALID"
    # The same model, lifted (one polynomial per lifted state): Theorems 11-12.
    lifted, _ = fit_witness_ode(problem, theta, scales=(Q(1), Q(1, 5)))
    assert len(lifted.pieces[0]) == 2
    cert = make_certificate_ode(problem, [(theta, lifted)])
    assert not ode.direct_mode(ode.load_problem(cert["problem"]), cert["witnesses"][0])
    assert differential(cert)["verdict"] == "VALID"
    shipped = json.loads((ROOT / "examples/gallery/michaelis_menten.json").read_text())
    assert [len(w["pieces"][0]) for w in shipped["witnesses"]] == [2, 2]
    assert differential(shipped)["verdict"] == "VALID"
    # A user-state witness for a model whose lifting adds nothing stays on the lifting
    # path (the counts cannot tell the modes apart): -x/k has only a derived constant.
    from twindex.ode import ODEModel
    const = ODEModel(["x"], ["k"], ["-x/k"], ["1"])
    _, _, cert = rational_witness(const, ("2",), ["1/2", "1"], "1/100", [("1", "3")], "x")
    assert not ode.direct_mode(ode.load_problem(cert["problem"]), cert["witnesses"][0])
    assert differential(cert)["verdict"] == "VALID"
