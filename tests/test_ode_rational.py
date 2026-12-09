"""Direct rational tubes (THEORY Theorem 13): candidates for the user's states only."""
import json
import random
from fractions import Fraction as F

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.elementary import rational_form
from twindex.mpoly import evaluate_rational
from twindex.ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    check_witness_ode,
    make_certificate_ode,
)
from twindex.poly import Poly
from twindex.solver_ode import _pieces, fit_witness_ode, simulate

# One state with a small saturating denominator: lifting 1/(1/200 + M) expands
# strongly near M = 0, the original equation does not.
SAT = ODEModel(['M'], ['a'], ['a*(1 - M) - (3/2)*M/(1/200 + M)'], ['1/100'])


def sat_problem(eps=F(1, 100)):
    theta = (F(1),)
    dense = simulate(SAT, theta, 2, rtol=1e-12, atol=1e-14)
    ms = tuple((F(t), 'M', F(f'{float(dense(t)[0]):.12f}')) for t in (0, 1, 2))
    return ODEProblem(SAT, ms, eps, ((F(1, 2), F(2)),), 0), theta, dense


def rational_candidate(problem, theta, dense, segments=64, degree=10, delta=F(1, 10**4)):
    breaks, pieces = _pieces(problem.model, dense, problem.horizon, segments, degree, 52)
    nu = len(problem.model.user_states)
    return ODECandidate(breaks, tuple(ps[:nu] for ps in pieces), delta)


def test_rational_form_equals_the_expression():
    rhs = ['a*(1 - M)/(K + M)**2 - M/(1/200 + M) + 3', '(x - 1/(y + 2))**-1 * x']
    for states, params, text in ((['M'], ['a', 'K'], rhs[0]), (['x', 'y'], [], rhs[1])):
        (num, den), = rational_form(states, params, [text])
        rng = random.Random(0)
        for _ in range(20):
            env = {n: F(rng.randint(1, 50), rng.randint(1, 7)) for n in ('t', *states, *params)}
            assert num(env) / den(env) == evaluate_rational(text, env)
    assert rational_form(['x'], [], ['exp(x)/x']) is None


def test_rational_mode_certifies_where_lifting_cannot():
    problem, theta, dense = sat_problem()
    cand = rational_candidate(problem, theta, dense)
    rep = check_witness_ode(problem, theta, cand)
    assert rep.verdict is Verdict.VALID, rep.reasons
    # The same mesh lifted (2 states) fails on its log-norm bound.
    breaks, pieces = _pieces(SAT, dense, problem.horizon, 64, 10, 52)
    lifted = check_witness_ode(problem, theta, ODECandidate(breaks, pieces, F(1, 10**4)))
    assert lifted.verdict is Verdict.INCONCLUSIVE
    assert max(F(r['mu']) for r in rep.details['segments']) < 50


def test_fit_witness_prefers_rational_and_certificate_round_trips():
    problem, theta, _ = sat_problem()
    cand, rep = fit_witness_ode(problem, theta, segments=8, max_segments=64)
    assert rep.verdict is Verdict.VALID
    assert len(cand.pieces[0]) == 1          # user state only: Theorem 13
    cert = json.loads(json.dumps(make_certificate_ode(problem, [(theta, cand)])))
    assert check_certificate(cert).verdict is Verdict.VALID


def test_rational_mode_is_sound_against_tampering():
    problem, theta, dense = sat_problem()
    cand = rational_candidate(problem, theta, dense)
    cert = make_certificate_ode(problem, [(theta, cand)])
    far = json.loads(json.dumps(cert))
    far['problem']['measurements'][2][2] = '7/10'        # far outside the noise bound
    assert check_certificate(far).verdict is Verdict.INVALID
    bad_piece = json.loads(json.dumps(cert))
    bad_piece['witnesses'][0]['pieces'][5][0][0] = '1/2'
    assert check_certificate(bad_piece).verdict is not Verdict.VALID
    tiny = json.loads(json.dumps(cert))
    tiny['witnesses'][0]['delta'] = '1/1000000000000000000000000'
    assert check_certificate(tiny).verdict is not Verdict.VALID
    other = json.loads(json.dumps(cert))
    other['problem']['model']['rhs'][0] = 'a*(1 - M) - 2*M/(1/200 + M)'
    assert check_certificate(other).verdict is not Verdict.VALID


def test_vanishing_denominator_is_inconclusive():
    model = ODEModel(['x'], ['a'], ['a/x'], ['1/1000'])
    # A candidate that passes through zero: the denominator cannot be signed.
    cand = ODECandidate((F(0), F(1)), ((Poly([F(-1, 2), F(1)]),),), F(1, 100))
    problem = ODEProblem(model, ((F(1), 'x', F(1, 2)),), F(1, 10), ((F(0), F(1)),), 0)
    rep = check_witness_ode(problem, (F(1, 2),), cand)
    assert rep.verdict is Verdict.INCONCLUSIVE
    assert 'may vanish' in rep.reasons[0]


def test_piece_count_selects_the_mode():
    problem, theta, dense = sat_problem()
    cand = rational_candidate(problem, theta, dense)
    cert = make_certificate_ode(problem, [(theta, cand)])
    exp_model = json.loads(json.dumps(cert))
    exp_model['problem']['model']['rhs'][0] = 'a*(1 - M) - exp(M)'
    rep = check_certificate(exp_model)            # exp needs lifting: one piece is too few
    assert rep.verdict is Verdict.INVALID and 'malformed' in rep.reasons[0]


@pytest.mark.parametrize('name', ['michaelis_menten', 'hill_repression'])
def test_templates_certify_in_rational_mode(name):
    from pathlib import Path

    from twindex.identify import read_ode_model
    root = Path(__file__).resolve().parents[1] / 'examples/ode_templates'
    md = json.loads((root / f'{name}.manifest.json').read_text())
    model = read_ode_model(root / md['model'])
    assert model.rational is not None
    theta = tuple(F(v) for v in md['nominal'])
    horizon = max(F(t) for t in md['measurement_times'])
    dense = simulate(model, theta, horizon)
    nu = len(model.user_states)
    obs = md['observable']

    def value(t):
        u = dense(float(t))[:nu]
        return model.observable(obs)({s: F(f'{float(v):.15f}')
                                      for s, v in zip(model.user_states, u, strict=True)})
    ms = tuple((F(t), obs, F(f'{float(value(F(t))):.12f}')) for t in md['measurement_times'])
    problem = ODEProblem(model, ms, F(md['epsilon']), tuple(
        (F(a), F(b)) for a, b in md['box']), model.params.index(md['target']))
    cand, rep = fit_witness_ode(problem, theta, segments=8, max_segments=128)
    assert rep.verdict is Verdict.VALID
    assert len(cand.pieces[0]) == nu


@pytest.mark.parametrize('rhs', ['-Vmax*S/(S-S)', '-Vmax*S*(S-S)**-1'])
def test_identically_zero_denominator_is_a_verdict_not_a_crash(rhs):
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    cert = json.loads((root / 'examples/gallery/michaelis_menten.json').read_text())
    cert['problem']['model']['rhs'] = [rhs]
    assert check_certificate(cert).verdict is Verdict.INVALID


@pytest.mark.parametrize('rhs', ['1/(1/y)', '(1/y)**(-1)', 'y**2/(y**2/y)',
                                 'y*(1/y)**0', 'y + (k/y)**0 - 1'])
def test_inner_denominator_crossing_zero_is_not_valid(rhs):
    """x' = 1/(1/y) is undefined where y = 0, although it simplifies to y.

    With y = 1/2 - t the solution of the simplified system crosses y = 0 at
    t = 1/2, so the model as written has no solution on [0, 1]. Neither checker
    may call the parameter data-compatible.
    """
    import twindex_ref
    m = ODEModel(['x', 'y'], ['k'], [rhs, '-k'], ['0', '1/2'], {'x': 'x', 'y': 'y'})
    px, py = Poly([F(0), F(1, 2), F(-1, 2)]), Poly([F(1, 2), F(-1)])
    cand = ODECandidate((F(0), F(1)), ((px, py),), F(1, 100), (F(10), F(1)))
    pr = ODEProblem(m, ((F(1), 'x', F(0)), (F(1), 'y', F(-1, 2))), F(1, 10),
                    ((F(0), F(2)),), 0)
    assert check_witness_ode(pr, [F(1)], cand).verdict != Verdict.VALID
    cert = json.loads(json.dumps(make_certificate_ode(pr, [([F(1)], cand)])))
    assert check_certificate(cert).verdict != Verdict.VALID
    assert twindex_ref.check_certificate(cert)['verdict'] != 'VALID'
