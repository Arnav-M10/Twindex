"""SBML subset import: faithful translation or a refusal that names the construct."""
import json
import math

import pytest

pytest.importorskip('libsbml')

from twindex.cli import main  # noqa: E402
from twindex.identify import read_ode_model  # noqa: E402
from twindex.sbml import SBMLError, sbml_to_model  # noqa: E402

HEAD = ('<?xml version="1.0" encoding="UTF-8"?>\n<sbml xmlns="http://www.sbml.org/sbml/level3/'
        'version2/core" level="3" version="2"><model id="m">')
MATH = '<math xmlns="http://www.w3.org/1998/Math/MathML">{}</math>'


def doc(body):
    return HEAD + body + '</model></sbml>'


DECAY = doc(
    '<listOfCompartments><compartment id="V" size="2" constant="true"/></listOfCompartments>'
    '<listOfSpecies>'
    '<species id="A" compartment="V" initialConcentration="1.5" hasOnlySubstanceUnits="false"'
    ' boundaryCondition="false" constant="false"/>'
    '<species id="B" compartment="V" initialConcentration="0" hasOnlySubstanceUnits="false"'
    ' boundaryCondition="false" constant="false"/></listOfSpecies>'
    '<listOfParameters><parameter id="k" value="0.3" constant="true"/></listOfParameters>'
    '<listOfReactions><reaction id="r" reversible="false">'
    '<listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/>'
    '</listOfReactants><listOfProducts><speciesReference species="B" stoichiometry="1"'
    ' constant="true"/></listOfProducts><kineticLaw>'
    + MATH.format('<apply><times/><ci>V</ci><ci>k</ci><ci>A</ci></apply>')
    + '</kineticLaw></reaction></listOfReactions>')


def write(tmp_path, text, name='m.xml'):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_decay_matches_analytic_solution(tmp_path):
    from twindex.solver_ode import simulate
    model, notes = sbml_to_model(write(tmp_path, DECAY))
    assert model['states'] == ['A', 'B'] and model['params'] == ['k']
    assert model['initial'] == ['3/2', '0'] and model['prior'] == {'k': ['3/100', '3']}
    assert any('GUESSED' in n for n in notes)
    out = write(tmp_path, json.dumps(model), 'model.json')
    parsed = read_ode_model(out)
    sol = simulate(parsed, ['3/10'], 2, rtol=1e-10, atol=1e-12)
    a, b = sol(2.0)
    assert a == pytest.approx(1.5 * math.exp(-0.6), rel=1e-8)
    assert a + b == pytest.approx(1.5, rel=1e-8)


def test_function_definitions_local_parameters_and_fixed_values(tmp_path):
    text = DECAY.replace(
        '<listOfCompartments>',
        '<listOfFunctionDefinitions><functionDefinition id="mm">'
        + MATH.format('<lambda><bvar><ci>s</ci></bvar><bvar><ci>vm</ci></bvar>'
                      '<bvar><ci>km</ci></bvar><apply><divide/><apply><times/><ci>vm</ci>'
                      '<ci>s</ci></apply><apply><plus/><ci>km</ci><ci>s</ci></apply></apply>'
                      '</lambda>')
        + '</functionDefinition></listOfFunctionDefinitions><listOfCompartments>').replace(
        MATH.format('<apply><times/><ci>V</ci><ci>k</ci><ci>A</ci></apply>'),
        MATH.format('<apply><ci>mm</ci><ci>A</ci><ci>k</ci><ci>Km</ci></apply>')
        + '<listOfLocalParameters><localParameter id="Km" value="2"/></listOfLocalParameters>')
    model, _ = sbml_to_model(write(tmp_path, text), observe=['B'])
    assert model['observables'] == {'B': 'B'}
    read_ode_model(write(tmp_path, json.dumps(model), 'model.json'))  # parses
    assert '(2)' in model['rhs'][0] and 'Km' not in model['rhs'][0]
    fixed, notes = sbml_to_model(write(tmp_path, text), params=[])
    assert fixed['params'] == [] and '(3/10)' in fixed['rhs'][0]
    assert any('Fixed at their SBML values: k.' in n for n in notes)


@pytest.mark.parametrize('change, message', [
    (('</listOfReactions>', '</listOfReactions><listOfEvents><event useValuesFromTriggerTime='
      '"true"><trigger initialValue="true" persistent="true">' + MATH.format(
          '<apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/'
          'symbols/time">t</csymbol><cn>1</cn></apply>') + '</trigger></event></listOfEvents>'),
     'events'),
    (('<apply><times/><ci>V</ci><ci>k</ci><ci>A</ci></apply>',
      '<apply><power/><ci>A</ci><cn>0.5</cn></apply>'), 'only integer powers'),
    (('<apply><times/><ci>V</ci><ci>k</ci><ci>A</ci></apply>',
      '<apply><ln/><ci>A</ci></apply>'), 'unsupported math'),
    (('<compartment id="V" size="2" constant="true"/>',
      '<compartment id="V" size="2" constant="false"/>'), 'not constant'),
])
def test_unsupported_constructs_are_refused(tmp_path, change, message):
    with pytest.raises(SBMLError, match=message):
        sbml_to_model(write(tmp_path, DECAY.replace(*change)))


def test_cli_import_then_ode_runs(tmp_path, capsys):
    out = tmp_path / 'model.json'
    assert main(['import-sbml', str(write(tmp_path, DECAY)), '--observe', 'A',
                 '--output', str(out)]) == 0
    text = capsys.readouterr().out
    assert 'free parameters: k' in text and 'GUESSED' in text
    assert main(['import-sbml', str(write(tmp_path, DECAY)), '--params', 'nope']) == 2
    assert "'nope' is not a global parameter" in capsys.readouterr().out


def test_assignment_rules_local_parameters_and_hill_exponents(tmp_path):
    # Hill repression: production = vmax / (1 + (R/K)^n) with R an assignment rule
    # R := 2*A, n a global integer parameter, vmax local to the reaction.
    text = DECAY.replace(
        '<listOfParameters><parameter id="k" value="0.3" constant="true"/></listOfParameters>',
        '<listOfParameters><parameter id="k" value="0.3" constant="true"/>'
        '<parameter id="K" value="0.5" constant="true"/>'
        '<parameter id="n" value="2" constant="true"/>'
        '<parameter id="R" value="0" constant="false"/></listOfParameters>'
        '<listOfRules><assignmentRule variable="R">'
        + MATH.format('<apply><times/><cn type="integer">2</cn><ci>A</ci></apply>')
        + '</assignmentRule></listOfRules>').replace(
        '</listOfReactions>',
        '<reaction id="make" reversible="false"><listOfProducts><speciesReference species="B"'
        ' stoichiometry="1" constant="true"/></listOfProducts><kineticLaw>'
        + MATH.format('<apply><divide/><ci>vmax</ci><apply><plus/><cn type="integer">1</cn>'
                      '<apply><power/><apply><divide/><ci>R</ci><ci>K</ci></apply><ci>n</ci>'
                      '</apply></apply></apply>')
        + '<listOfLocalParameters><localParameter id="vmax" value="0.4"/>'
          '</listOfLocalParameters></kineticLaw></reaction></listOfReactions>')
    model, notes = sbml_to_model(write(tmp_path, text), params=['K', 'make_vmax'])
    assert model['params'] == ['K', 'make_vmax']
    assert model['prior']['make_vmax'] == ['1/25', '4']
    assert any('Inlined assignment rules: R.' in n for n in notes)
    assert '**2' in model['rhs'][1] and 'R' not in model['rhs'][1].replace('make', '')
    with pytest.raises(SBMLError, match='used as an exponent'):
        sbml_to_model(write(tmp_path, text), params=['n'])
    # B' = (k*A*V + vmax/(1 + (2A/K)^2)) / V at A = 3/2, B = 0, K = 1/2, vmax = 2/5.
    from twindex.solver_ode import simulate
    parsed = read_ode_model(write(tmp_path, json.dumps(model), 'model.json'))
    sol = simulate(parsed, ['1/2', '2/5'], 1, rtol=1e-12, atol=1e-14)
    h = 1e-4
    slope = (sol(h)[1] - sol(0)[1]) / h
    expected = (0.3 * 1.5 * 2 + 0.4 / (1 + (2 * 1.5 / 0.5) ** 2)) / 2
    assert slope == pytest.approx(expected, rel=1e-3)


def test_time_dependent_input_is_imported_and_certified_by_both_checkers(tmp_path, capsys):
    """SBML ``time`` becomes t: a decaying input exp(-a*time) (as in Boehm et al. 2014)."""
    import twindex_ref
    from twindex.checker import check_certificate
    from twindex.solver_ode import simulate
    feed = ('<reaction id="feed" reversible="false"><listOfProducts><speciesReference '
            'species="A" stoichiometry="1" constant="true"/></listOfProducts><kineticLaw>'
            + MATH.format('<apply><times/><ci>V</ci><apply><exp/><apply><times/><cn>-1</cn>'
                          '<ci>a</ci><csymbol encoding="text" definitionURL="http://www.sbml'
                          '.org/sbml/symbols/time">time</csymbol></apply></apply></apply>')
            + '</kineticLaw></reaction></listOfReactions>')
    text = DECAY.replace('</listOfReactions>', feed).replace(
        '<parameter id="k" value="0.3" constant="true"/>',
        '<parameter id="k" value="0.3" constant="true"/>'
        '<parameter id="a" value="2" constant="true"/>')
    model, _ = sbml_to_model(write(tmp_path, text), params=['k'], observe=['A'])
    assert 'exp' in model['rhs'][0] and 't' in model['rhs'][0]
    path = write(tmp_path, json.dumps(model), 'model.json')
    # A' = -k A + exp(-2t), A(0) = 3/2: closed form for k = 3/10.
    exact = lambda t: (1.5 + 1 / 1.7) * math.exp(-0.3 * t) - math.exp(-2 * t) / 1.7  # noqa: E731
    sol = simulate(read_ode_model(path), ['3/10'], 3, rtol=1e-10, atol=1e-12)
    assert sol(3.0)[0] == pytest.approx(exact(3.0), rel=1e-8)
    rows = ['t,observable,y'] + [f'{t},A,{exact(t):.6f}' for t in (0, 0.5, 1, 2, 3)]
    data = write(tmp_path, '\n'.join(rows) + '\n', 'data.csv')
    out = tmp_path / 'run'
    code = main(['ode', str(path), str(data), '--eps', '1/20', '--box', 'k=1/10,1',
                 '--target', 'k', '--output', str(out)])
    assert code == 0, capsys.readouterr().out
    cert = json.loads((out / 'certificate.json').read_text())
    assert check_certificate(cert).verdict.name == 'VALID'
    assert twindex_ref.check_certificate(cert)['verdict'] == 'VALID'
