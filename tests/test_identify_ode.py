"""Public one-call workflow, exact CSV input and honest failure semantics."""
import json
import os
from fractions import Fraction as Q
from pathlib import Path

import pytest

from twindex import identify_ode
from twindex.checker import Verdict, check_certificate
from twindex.cli import main
from twindex.identify import read_ode_data, read_ode_model
from twindex.ode import ODEModel

FAST = dict(segments=1, degree=3, max_segments=1, max_degree=3)


def linear(**kwargs):
    options = dict(starts=1, max_iter=15, fit_options=FAST)
    options.update(kwargs)
    return identify_ode(ODEModel(['u'], ['a', 'b'], ['a+b'], ['0']),
                        [('1', 'u', '1')], '1/100', [(0, 1), (0, 1)], 'a',
                        **options)


def test_one_call_pair_report_and_replay(tmp_path):
    r = linear(estimate=['1/2', '1/2'], output=tmp_path)
    assert r.status == 'certified_pair' and r.lower > Q(9, 10)
    assert r.typed().lower == r.lower and r.typed().upper is None
    assert r.numerical_audit.certified is False
    replay = check_certificate(json.loads(r.paths['certificate'].read_text()))
    assert replay.verdict is Verdict.VALID
    assert 'No U claimed' in r.paths['report'].read_text()
    assert r.paths['figure'].exists()
    assert json.loads(r.paths['result'].read_text())['lower'] == str(r.lower)


@pytest.mark.parametrize('value,status,verdict', [
    ('1', 'witness_only', Verdict.VALID),
    ('3', 'incompatible', Verdict.INVALID),
])
def test_fixed_prior_never_proves_uniqueness(value, status, verdict):
    r = identify_ode(ODEModel(['u'], ['a'], ['a'], ['0']),
                     [('1', 'u', value)], '1/100', [(1, 1)], 0,
                     starts=1, max_iter=2, fit_options=FAST)
    assert r.status == status and r.report.verdict is verdict
    assert r.lower is None
    assert 'never the whole prior' in ' '.join(r.notes)


def test_failed_generation_clears_stale_proofs(tmp_path, monkeypatch):
    import twindex.solver_ode as solver
    for name in ('certificate.json', 'observations.png', 'numerical-audit.json'):
        (tmp_path / name).write_text('stale')

    def fail(*args, **kwargs):
        raise RuntimeError('integration failed')
    monkeypatch.setattr(solver, 'simulate', fail)
    r = linear(estimate=[0, 1], output=tmp_path)
    assert r.status == 'inconclusive' and r.certificate is None and r.lower is None
    assert r.typed().verdict is Verdict.INCONCLUSIVE
    assert not (tmp_path / 'certificate.json').exists()
    assert not (tmp_path / 'observations.png').exists()
    assert 'INCONCLUSIVE' in r.paths['report'].read_text()


def test_exact_csv_and_rejection(tmp_path):
    path = tmp_path / 'data.csv'
    path.write_text('t,observable,y\n0.1,u,0.123456789012345678901\n')
    assert read_ode_data(path) == ((Q(1, 10), 'u', Q('0.123456789012345678901')),)
    for text in ('t,y\n1,1\n', 't,observable,y\n', 't,observable,y\n1,u,\n',
                 't,observable,y\n1,u,2,3\n', 't,observable,y\nNaN,u,2\n'):
        path.write_text(text)
        with pytest.raises(ValueError):
            read_ode_data(path)


def test_model_schema_reused(tmp_path):
    md = ODEModel(['u'], ['a'], ['a'], ['0']).to_dict()
    path = tmp_path / 'model.json'
    path.write_text(json.dumps(md))
    assert read_ode_model(path).to_dict() == md
    for mutation in ({**md, 'typo': []}, {**md, 'initial': [0]},
                     {**md, 'observables': {'u': 'sin(u)'}}):
        path.write_text(json.dumps(mutation))
        with pytest.raises(ValueError):
            read_ode_model(path)


def test_cli_pk_quickstart(tmp_path, capsys):
    folder = Path('examples/ode_quickstart')
    assert main(['ode', str(folder / 'model.json'), str(folder / 'data.csv'),
                 '--eps', '1/100', '--box', 'k10=0,1', '--box', 'k12=0,1',
                 '--box', 'k21=0,1', '--target', 'k10', '--output', str(tmp_path),
                 '--starts', '1', '--max-iter', '20']) == 0
    cert = json.loads((tmp_path / 'certificate.json').read_text())
    assert check_certificate(cert).verdict is Verdict.VALID
    out = capsys.readouterr().out
    # Plain-language summary: verdict, both twins, the worst-case consequence, files.
    assert out.startswith('VALID: proved that these data cannot pin down k10.')
    assert out.count('k10 = ') == 2 and 'within +-1/100' in out
    gap = Q(cert['claim']['gap'])
    assert f'exact gap {gap}' in out and f'{float(gap / 2):.4g} in the worst case' in out
    assert f'twindex check {tmp_path / "certificate.json"}' in out


@pytest.mark.parametrize('boxes,message', [
    (['k10=0,1', 'k1=0,1'], "'k1', which is not a model parameter (parameters: k10, k12, k21)"),
    (['k10=0,1'], '--box is missing for k12, k21'),
    (['k10=0,1', 'k10=0,2', 'k12=0,1', 'k21=0,1'], "--box gives 'k10' twice"),
    (['k10=0'], "--box 'k10=0' must look like NAME=LO,HI"),
])
def test_cli_explains_box_mistakes(tmp_path, capsys, boxes, message):
    folder = Path('examples/ode_quickstart')
    argv = ['ode', str(folder / 'model.json'), str(folder / 'data.csv'), '--eps', '1/100',
            '--target', 'k10', '--output', str(tmp_path)]
    for box in boxes:
        argv += ['--box', box]
    assert main(argv) == 2
    assert message in capsys.readouterr().out


def test_cli_explains_target_and_other_outcomes(tmp_path, capsys):
    from types import SimpleNamespace

    from twindex.checker import Report
    from twindex.cli import explain_ode
    folder = Path('examples/ode_quickstart')
    assert main(['ode', str(folder / 'model.json'), str(folder / 'data.csv'), '--eps', '1/100',
                 '--box', 'k10=0,1', '--box', 'k12=0,1', '--box', 'k21=0,1',
                 '--target', 'K10', '--output', str(tmp_path)]) == 2
    assert "--target 'K10' is not a model parameter" in capsys.readouterr().out
    one = {'witnesses': [{'theta': ['1/2']}]}
    cases = [('witness_only', Verdict.VALID, one, 'no twin was found'),
             ('incompatible', Verdict.INVALID, None, 'does not fit the data'),
             ('inconclusive', Verdict.INCONCLUSIVE, None, 'nothing was proved either way')]
    for status, verdict, cert, phrase in cases:
        result = SimpleNamespace(status=status, lower=None, certificate=cert,
                                 report=Report(verdict, ('why',)))
        text = explain_ode(result, ('a',), 'a', '1/10', 'out')
        assert text.startswith(verdict.value) and phrase in text
        assert f"twindex check {os.path.join('out', 'certificate.json')}" in text


@pytest.mark.parametrize('data,expected', [('1', 0), ('3', 1)])
def test_cli_exit_codes(tmp_path, data, expected):
    md = ODEModel(['u'], ['a'], ['a'], ['0']).to_dict()
    (tmp_path / 'model.json').write_text(json.dumps(md))
    (tmp_path / 'data.csv').write_text(f't,observable,y\n1,u,{data}\n')
    assert main(['ode', str(tmp_path / 'model.json'), str(tmp_path / 'data.csv'),
                 '--eps', '1/100', '--box', 'a=1,1', '--target', 'a',
                 '--output', str(tmp_path / 'out')]) == expected


@pytest.mark.parametrize('kwargs', [dict(estimate=[0]), dict(estimate=[2, 0]),
                                    dict(target='missing'), dict(starts=0)])
def test_invalid_inputs_raise(kwargs):
    if 'target' in kwargs:
        with pytest.raises(ValueError):
            identify_ode(ODEModel(['u'], ['a'], ['a'], ['0']),
                         [(1, 'u', 1)], '1/100', [(0, 1)], **kwargs)
    else:
        with pytest.raises(ValueError):
            linear(**kwargs)


def test_cli_integration_failure_is_inconclusive(tmp_path, monkeypatch):
    import twindex.solver_ode as solver

    def fail(*args, **kwargs):
        raise RuntimeError('integration failed')
    monkeypatch.setattr(solver, 'simulate', fail)
    (tmp_path / 'model.json').write_text(json.dumps(
        ODEModel(['u'], ['a'], ['a'], ['0']).to_dict()))
    (tmp_path / 'data.csv').write_text('t,observable,y\n1,u,1\n')
    assert main(['ode', str(tmp_path / 'model.json'), str(tmp_path / 'data.csv'),
                 '--eps', '1/100', '--box', 'a=0,2', '--target', 'a',
                 '--output', str(tmp_path / 'out')]) == 2


def test_exact_seed_survives_numerical_audit_failure(monkeypatch):
    import twindex.general as general

    def fail(*args, **kwargs):
        raise RuntimeError('optimizer failed')
    monkeypatch.setattr(general, 'audit_model', fail)
    r = linear(estimate=['1/2', '1/2'])
    assert r.status == 'witness_only' and r.lower is None
    assert r.report.verdict is Verdict.VALID
    assert r.numerical_audit is None


def test_per_row_noise_workflow_csv_report(tmp_path):
    path = tmp_path / 'noise.csv'
    path.write_text('t,observable,y,noise\n0,u,0,0.02\n1,u,1,0.2\n')
    measurements, noise = read_ode_data(path, with_noise=True)
    assert noise == (Q(1, 50), Q(1, 5))
    with pytest.raises(ValueError, match='with_noise'):
        read_ode_data(path)
    r = identify_ode(ODEModel(['u'], ['a'], ['a'], ['0']), measurements,
                     '1/1000', [(1, 1)], noise=noise, output=tmp_path / 'out',
                     starts=1, max_iter=2, fit_options=FAST)
    assert r.report.verdict is Verdict.VALID
    assert r.certificate['problem']['noise'] == ['1/50', '1/5']
    assert r.numerical_audit.problem['epsilon'] == [0.02, 0.2]
    assert '± Noise' in r.paths['report'].read_text()
    for bound in ('0', '-1', '', 'NaN'):
        path.write_text(f't,observable,y,noise\n1,u,1,{bound}\n')
        with pytest.raises(ValueError):
            read_ode_data(path, with_noise=True)


def test_cli_accepts_noise_column(tmp_path):
    (tmp_path / 'model.json').write_text(json.dumps(
        ODEModel(['u'], ['a'], ['a'], ['0']).to_dict()))
    (tmp_path / 'data.csv').write_text('t,observable,y,noise\n1,u,1.1,0.2\n')
    assert main(['ode', str(tmp_path / 'model.json'), str(tmp_path / 'data.csv'),
                 '--eps', '1/1000', '--box', 'a=1,1', '--target', 'a',
                 '--output', str(tmp_path / 'out')]) == 0
    cert = json.loads((tmp_path / 'out/certificate.json').read_text())
    assert cert['problem']['noise'] == ['1/5']


def test_cli_errors_name_the_fix():
    from twindex.cli import describe_error
    missing = ModuleNotFoundError("No module named 'scipy'", name='scipy')
    assert "pip install 'twindex[ode]'" in describe_error(missing)
    assert describe_error(FileNotFoundError(2, 'No such file', 'data.csv')) == \
        'file not found: data.csv'
    assert describe_error(ValueError('plain')) == 'plain'


def test_cli_missing_file_is_plain(tmp_path, capsys):
    folder = Path('examples/ode_quickstart')
    assert main(['ode', str(folder / 'model.json'), str(tmp_path / 'nope.csv'), '--eps', '1/100',
                 '--box', 'k10=0,1', '--box', 'k12=0,1', '--box', 'k21=0,1',
                 '--target', 'k10', '--output', str(tmp_path / 'o')]) == 2
    assert f"file not found: {tmp_path / 'nope.csv'}" in capsys.readouterr().out


def test_failure_message_suggests_eps_from_best_fit():
    from types import SimpleNamespace

    from twindex.cli import misfit_hint
    audit = SimpleNamespace(local={'max_scaled_misfit': 3.0})
    hint = misfit_hint(SimpleNamespace(numerical_audit=audit), '1/100')
    assert '3 times the noise bound' in hint and '--eps 0.033' in hint
    inside = SimpleNamespace(local={'max_scaled_misfit': 0.5})
    assert misfit_hint(SimpleNamespace(numerical_audit=inside), '1/100') == ''
    assert misfit_hint(SimpleNamespace(numerical_audit=None), '1/100') == ''


def test_input_errors_point_to_the_fix(tmp_path):
    from twindex.elementary import _parse
    from twindex.mpoly import ExpressionError
    for text, hint in [('S^2', 'use [*][*] for powers'), ('log(S)', "function 'log' is not")]:
        with pytest.raises(ExpressionError, match=hint):
            _parse(text, ['S'])
    data = tmp_path / 'd.csv'
    data.write_text('Time,Obs,Value\n0,I,1/100\n1,I,0.02\n')
    rows = read_ode_data(data)
    assert rows[0] == (Q(0), 'I', Q(1, 100)) and rows[1][2] == Q(1, 50)
    data.write_text('when,I,0.01\n')
    with pytest.raises(ValueError, match='found columns: when, I, 0.01'):
        read_ode_data(data)
    data.write_text('t,observable,y,sigma\n0,I,1,1\n')
    with pytest.raises(ValueError, match='t,observable,y'):
        read_ode_data(data)


def test_model_file_prior_gives_default_boxes(tmp_path):
    model = json.loads(Path('examples/ode_quickstart/model.json').read_text())
    model['prior'] = {'k10': ['0', '1'], 'k12': ['0', '1'], 'k21': [0, 1]}
    path = tmp_path / 'm.json'
    path.write_text(json.dumps(model))
    parsed, prior = read_ode_model(path, with_prior=True)
    assert prior == {'k10': ('0', '1'), 'k12': ('0', '1'), 'k21': ('0', '1')}
    assert read_ode_model(path).params == parsed.params  # prior is ignored by default
    model['prior'] = {'k99': ['0', '1']}
    path.write_text(json.dumps(model))
    with pytest.raises(ValueError, match="prior names 'k99'"):
        read_ode_model(path, with_prior=True)
    model['prior'] = {'k10': '0,1'}
    path.write_text(json.dumps(model))
    with pytest.raises(ValueError, match='prior must look like'):
        read_ode_model(path, with_prior=True)


def test_model_file_estimate_is_read_and_checked(tmp_path):
    model = json.loads(Path('examples/ode_quickstart/model.json').read_text())
    model['estimate'] = {'k10': '1/2', 'k12': '1/3', 'k21': 1}
    path = tmp_path / 'm.json'
    path.write_text(json.dumps(model))
    parsed, start = read_ode_model(path, with_estimate=True)
    assert start == {'k10': '1/2', 'k12': '1/3', 'k21': '1'}
    assert read_ode_model(path).params == parsed.params
    model['estimate'] = {'k99': '1'}
    path.write_text(json.dumps(model))
    with pytest.raises(ValueError, match="estimate names 'k99'"):
        read_ode_model(path, with_estimate=True)
    model['estimate'] = ['1', '2', '3']
    path.write_text(json.dumps(model))
    with pytest.raises(ValueError, match='estimate must look like'):
        read_ode_model(path)


def test_cli_noise_column_needs_no_eps(tmp_path, capsys):
    (tmp_path / 'model.json').write_text(json.dumps(
        ODEModel(['u'], ['a'], ['a'], ['0']).to_dict()))
    (tmp_path / 'data.csv').write_text('t,observable,y,noise\n1,u,1.1,0.2\n')
    assert main(['ode', str(tmp_path / 'model.json'), str(tmp_path / 'data.csv'),
                 '--box', 'a=1,1', '--target', 'a', '--output', str(tmp_path / 'out')]) == 0
    assert 'within +-' not in capsys.readouterr().out
    (tmp_path / 'plain.csv').write_text('t,observable,y\n1,u,1.1\n')
    assert main(['ode', str(tmp_path / 'model.json'), str(tmp_path / 'plain.csv'),
                 '--box', 'a=1,1', '--target', 'a', '--output', str(tmp_path / 'o2')]) == 2
    assert 'give --eps' in capsys.readouterr().out
