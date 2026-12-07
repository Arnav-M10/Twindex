"""PEtab import: conditions, renamed and fixed parameters, noise bounds, refusals."""
import json
from fractions import Fraction as F

import pytest

pytest.importorskip('libsbml')
pytest.importorskip('yaml')

from twindex.cli import main  # noqa: E402
from twindex.petab import PEtabError, petab_to_problem  # noqa: E402


def write_sbml(path, rule=False):
    import libsbml
    doc = libsbml.SBMLDocument(3, 1)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId('cell')
    c.setSize(1)
    c.setConstant(True)
    for sid in ('x', 'y'):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment('cell')
        s.setInitialConcentration(0)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
    for pid, value in (('k', 1.0), ('x0', 2.0), ('scale', 1.0), ('kx', 0.5)):
        p = m.createParameter()
        p.setId(pid)
        p.setValue(value)
        p.setConstant(True)
    if rule:                       # total = x + y, defined by an assignment rule
        p = m.createParameter()
        p.setId('total')
        p.setConstant(False)
        r = m.createAssignmentRule()
        r.setVariable('total')
        r.setMath(libsbml.parseL3Formula('x + y'))
    ia = m.createInitialAssignment()
    ia.setSymbol('x')
    ia.setMath(libsbml.parseL3Formula('x0 * scale'))
    for rid, law, src, dst in (('r1', 'k * x', 'x', 'y'), ('r2', 'kx * y', 'y', None)):
        r = m.createReaction()
        r.setId(rid)
        r.setReversible(False)
        r.setFast(False)
        ref = r.createReactant()
        ref.setSpecies(src)
        ref.setStoichiometry(1)
        ref.setConstant(True)
        if dst:
            ref = r.createProduct()
            ref.setSpecies(dst)
            ref.setStoichiometry(1)
            ref.setConstant(True)
        r.createKineticLaw().setMath(libsbml.parseL3Formula(law))
    libsbml.writeSBMLToFile(doc, str(path))


def write_problem(tmp_path, measurements=None, conditions=None, observables=None):
    write_sbml(tmp_path / 'model.xml')
    tables = {
        'parameters.tsv': [
            'parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate',
            'k_A\tlog10\t0.1\t10\t1\t1', 'x0\tlin\t1\t3\t2\t1', 'scale\tlin\t1\t1\t3\t0',
            'kx\tlin\t0.5\t0.5\t0.5\t0', 'sd\tlog10\t0.01\t1\t0.1\t1'],
        'conditions.tsv': conditions or ['conditionId\tk', 'A\tk_A', 'B\t2'],
        'observables.tsv': observables or [
            'observableId\tobservableFormula\tnoiseFormula\tobservableTransformation',
            'obs_x\tobservableParameter1_obs_x * x\tnoiseParameter1_obs_x\tlog10',
            'obs_y\ty\tnoiseParameter1_obs_y\tlin'],
        'measurements.tsv': measurements or [
            'observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
            '\tnoiseParameters',
            'obs_x\tA\t6\t0\t1\tsd', 'obs_x\tA\t2.2\t1\t1\tsd', 'obs_y\tA\t1.5\t1\t\tsd',
            'obs_x\tB\t6\t0\t1\tsd'],
    }
    for name, lines in tables.items():
        (tmp_path / name).write_text('\n'.join(lines) + '\n')
    (tmp_path / 'problem.yaml').write_text(
        'format_version: 1\nparameter_file: parameters.tsv\nproblems:\n'
        '- condition_files: [conditions.tsv]\n  measurement_files: [measurements.tsv]\n'
        '  observable_files: [observables.tsv]\n  sbml_files: [model.xml]\n')
    return tmp_path / 'problem.yaml'


def test_condition_renames_fixes_and_keeps_initial_assignments(tmp_path):
    model, rows, notes = petab_to_problem(write_problem(tmp_path), condition='A', eps='1/10')
    assert model['params'] == ['k_A', 'x0']
    assert model['prior'] == {'k_A': ['1/10', '10'], 'x0': ['1', '3']}
    assert model['estimate'] == {'k_A': '1', 'x0': '2'}   # PEtab nominal values
    assert model['initial'][0].replace(' ', '') in ('x0*3', '(x0*3)', 'x0*(3)')
    assert 'k_A' in model['rhs'][0] and 'kx' not in ' '.join(model['rhs'])
    assert model['observables'] == {'obs_x': '(1) * x', 'obs_y': 'y'}
    assert len(rows) == 3 and any('Fixed by the PEtab' in n for n in notes)
    assert not any('GUESSED' in n for n in notes)


def test_log10_bounds_are_outward_linear_intervals(tmp_path):
    _, rows, _ = petab_to_problem(write_problem(tmp_path), condition='A', eps='1/10')
    t, name, mid, half = rows[0]
    assert (t, name) == (0, 'obs_x')
    lo, hi = mid - half, mid + half
    assert float(lo) < 6 * 10 ** -0.1 < 6 * 10 ** 0.1 < float(hi)
    assert hi - 6 * F(10) ** 0 * F(12589254117941673, 10**16) < F(1, 10**6)  # tight, too
    assert rows[2] == (1, 'obs_y', F(3, 2), F(1, 10))                     # linear: unchanged


def test_sigmas_use_the_noise_formula_at_nominal_values(tmp_path):
    _, rows, notes = petab_to_problem(write_problem(tmp_path), condition='A', sigmas=3)
    assert rows[2][3] == F(3, 10)                       # 3 x sd (nominal 0.1)
    assert any('not a hard bound' in n for n in notes)


def test_fixed_condition_value(tmp_path):
    model, _, _ = petab_to_problem(write_problem(tmp_path), condition='B', eps=1)
    assert model['params'] == ['x0'] and 'k_A' not in ' '.join(model['rhs'])


@pytest.mark.parametrize('kw,match', [
    (dict(eps=1), 'several conditions'),
    (dict(condition='Z', eps=1), 'unknown condition'),
    (dict(condition='A'), 'exactly one'),
    (dict(condition='A', eps=1, sigmas=1), 'exactly one'),
    (dict(condition='A', eps=0), 'positive'),
])
def test_bad_requests(tmp_path, kw, match):
    with pytest.raises(PEtabError, match=match):
        petab_to_problem(write_problem(tmp_path), **kw)


@pytest.mark.parametrize('row,match', [
    ('obs_x\tA\t6\tinf\t1\tsd', 'steady-state'),
    ('obs_x\tA\t-1\t1\t1\tsd', 'positive measurement'),
    ('obs_x\tA\t6\t2\t2\tsd', 'observable parameters differ'),
])
def test_unsupported_measurements(tmp_path, row, match):
    header = ('observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
              '\tnoiseParameters')
    path = write_problem(tmp_path, measurements=[header, 'obs_x\tA\t6\t0\t1\tsd', row])
    with pytest.raises(PEtabError, match=match):
        petab_to_problem(path, condition='A', eps=1)


def test_preequilibration_is_refused(tmp_path):
    rows = ['observableId\tpreequilibrationConditionId\tsimulationConditionId\tmeasurement'
            '\ttime\tobservableParameters\tnoiseParameters', 'obs_x\tB\tA\t6\t0\t1\tsd']
    with pytest.raises(PEtabError, match='pre-equilibration'):
        petab_to_problem(write_problem(tmp_path, measurements=rows), condition='A', eps=1)


def test_cli_import_then_ode_runs(tmp_path, capsys):
    out = tmp_path / 'out'
    assert main(['import-petab', str(write_problem(tmp_path)), '--condition', 'A',
                 '--eps', '1/10', '--output', str(out)]) == 0
    printed = capsys.readouterr().out
    assert 'Next: twindex ode' in printed
    model = json.loads((out / 'model.json').read_text())
    assert (out / 'data.csv').read_text().startswith('t,observable,y,noise\n')
    from twindex.identify import read_ode_data, read_ode_model
    assert read_ode_model(out / 'model.json').params == tuple(model['params'])
    rows, noise = read_ode_data(out / 'data.csv', with_noise=True)
    assert len(rows) == len(noise) == 3
    assert main(['import-petab', str(tmp_path / 'problem.yaml'), '--eps', '1',
                 '--output', str(out)]) == 2
    assert 'several conditions' in capsys.readouterr().out


def test_absurd_log_noise_is_refused_not_overflowed(tmp_path):
    path = write_problem(tmp_path)
    table = (tmp_path / 'parameters.tsv').read_text().replace('sd\tlog10\t0.01\t1\t0.1\t1',
                                                              'sd\tlog10\t0.01\t1e5\t1e5\t1')
    (tmp_path / 'parameters.tsv').write_text(table)
    with pytest.raises(PEtabError, match='placeholder'):
        petab_to_problem(path, condition='A', sigmas=2)


def test_fix_holds_an_estimated_parameter_at_nominal(tmp_path):
    model, _, notes = petab_to_problem(write_problem(tmp_path), condition='A', eps=1,
                                       fix=['x0'])
    assert model['params'] == ['k_A'] and model['initial'][0].replace(' ', '') in (
        '2*3', '(2)*(3)', '(2*3)', '6')
    with pytest.raises(PEtabError, match='not PEtab parameters'):
        petab_to_problem(write_problem(tmp_path), condition='A', eps=1, fix=['nope'])


def test_workflow_guide_python_example_runs(tmp_path, capsys):
    """docs/workflows.md's Python block runs as written and prints what it promises."""
    import re
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    text = (root / 'docs/workflows.md').read_text()
    code = re.findall(r'```python\n(.*?)```', text, re.S)[0]
    code = code.replace("'examples/", f"'{root.as_posix()}/examples/")
    code = code.replace("'out_ca", f"'{tmp_path.as_posix()}/out_ca")
    exec(compile(code, 'workflows.md', 'exec'), {})  # noqa: S102
    out = capsys.readouterr().out
    assert 'certified_pair 3.5' in out and 'Verdict.VALID' in out   # gap varies by platform


def test_caret_powers_and_model_validation(tmp_path):
    obs = ['observableId\tobservableFormula\tnoiseFormula\tobservableTransformation',
           'obs_x\tx^2\t0.1\tlin', 'obs_y\ty\t0.1\tlin']
    path = write_problem(tmp_path, observables=obs, measurements=[
        'observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
        '\tnoiseParameters', 'obs_x\tA\t6\t0\t\t', 'obs_y\tA\t1\t1\t\t'])
    with pytest.raises(PEtabError, match='affine'):          # x^2 parsed as x**2, refused
        petab_to_problem(path, condition='A', eps=1)


def test_placeholder_noise_parameters_are_flagged(tmp_path):
    path = write_problem(tmp_path)
    _, _, notes = petab_to_problem(path, condition='A', sigmas=2)
    assert any(n.startswith('WARNING') and 'sd = 1/10' in n for n in notes)  # 0.1 = 10^-1
    table = (tmp_path / 'parameters.tsv').read_text().replace('sd\tlog10\t0.01\t1\t0.1\t1',
                                                               'sd\tlog10\t0.01\t1\t0.137\t1')
    (tmp_path / 'parameters.tsv').write_text(table)
    _, _, notes = petab_to_problem(path, condition='A', sigmas=2)
    assert not any(n.startswith('WARNING') for n in notes)
    assert any('check that these are the fitted values' in n for n in notes)
    _, _, notes = petab_to_problem(path, condition='A', eps='1/10')
    assert not any('estimated PEtab parameters' in n for n in notes)


def test_estimated_offsets_become_constant_states(tmp_path):
    obs = ['observableId\tobservableFormula\tnoiseFormula\tobservableTransformation',
           'obs_x\tx\t0.1\tlin',
           'obs_y\ty + observableParameter1_obs_y\t0.1\tlin']
    meas = ['observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
            '\tnoiseParameters', 'obs_x\tA\t2\t0\t\t', 'obs_y\tA\t1\t1\toff\t']
    path = write_problem(tmp_path, observables=obs, measurements=meas)
    table = (tmp_path / 'parameters.tsv').read_text() + 'off\tlin\t-1\t1\t0.25\t1\n'
    (tmp_path / 'parameters.tsv').write_text(table)
    model, rows, notes = petab_to_problem(path, condition='A', eps='1/10')
    assert model['params'][-1] == 'off' and model['prior']['off'] == ['-1', '1']
    assert model['estimate']['off'] == '1/4'
    assert model['states'][-1] == 'off_value' and model['rhs'][-1] == '0'
    assert model['initial'][-1] == 'off'
    assert model['observables']['obs_y'].replace(' ', '') == 'y+((off_value))'
    assert any('constant state' in n for n in notes)
    # A scale factor multiplying a state is not affine: refused with a hint.
    obs[2] = 'obs_y\tobservableParameter1_obs_y * y\t0.1\tlin'
    write_problem(tmp_path, observables=obs, measurements=meas)
    (tmp_path / 'parameters.tsv').write_text(table)
    with pytest.raises(PEtabError, match='scale factor'):
        petab_to_problem(path, condition='A', eps='1/10')


def test_observables_expand_assignment_rules(tmp_path):
    obs = ['observableId\tobservableFormula\tnoiseFormula\tobservableTransformation',
           'obs_t\ttotal\t0.1\tlin']
    meas = ['observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
            '\tnoiseParameters', 'obs_t\tA\t2\t0\t\t', 'obs_t\tA\t2\t1\t\t']
    path = write_problem(tmp_path, observables=obs, measurements=meas)
    write_sbml(tmp_path / 'model.xml', rule=True)
    model, _, _ = petab_to_problem(path, condition='A', eps='1/10')
    assert model['observables']['obs_t'].replace(' ', '') in ('(x+y)', '((x+y))')


def test_rule_variable_is_never_replaced_by_its_stored_value(tmp_path):
    """Regression: a rule-defined name used to become its SBML value (a constant)."""
    obs = ['observableId\tobservableFormula\tnoiseFormula\tobservableTransformation',
           'obs_t\ttotal\t0.1\tlin']
    meas = ['observableId\tsimulationConditionId\tmeasurement\ttime\tobservableParameters'
            '\tnoiseParameters', 'obs_t\tA\t2\t0\t\t', 'obs_t\tA\t2\t1\t\t']
    path = write_problem(tmp_path, observables=obs, measurements=meas)
    write_sbml(tmp_path / 'model.xml', rule=True)
    import libsbml
    doc = libsbml.readSBMLFromFile(str(tmp_path / 'model.xml'))
    doc.getModel().getParameter('total').setValue(0)        # a stored initial value
    libsbml.writeSBMLToFile(doc, str(tmp_path / 'model.xml'))
    model, _, _ = petab_to_problem(path, condition='A', eps='1/10')
    assert 'x' in model['observables']['obs_t'] and 'y' in model['observables']['obs_t']
