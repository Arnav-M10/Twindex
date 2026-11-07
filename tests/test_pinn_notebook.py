"""Run the notebook's actual proof cells without its optional Torch dependency."""
import json
from fractions import Fraction
from pathlib import Path

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate

ROOT = Path(__file__).resolve().parents[1]


def test_notebook_proof_cells(tmp_path, monkeypatch):
    notebook = json.loads((ROOT / 'notebooks/pinn_twin.ipynb').read_text(encoding='utf-8'))
    monkeypatch.chdir(tmp_path)
    namespace = {'__name__': '__notebook_test__'}
    cells = [c for c in notebook['cells'] if c['cell_type'] == 'code'
             and 'twindex' in c['metadata'].get('tags', [])]
    assert len(cells) == 2
    for cell in cells:
        exec(compile(''.join(cell['source']), 'pinn_twin.ipynb', 'exec'), namespace)
    pair = load_certificate(tmp_path / 'pinn_twin_evidence/pair.json')
    truth = load_certificate(tmp_path / 'pinn_twin_evidence/truth.json')
    assert pair.problem == truth.problem
    saved_pair = load_certificate(ROOT / 'notebooks/pinn_twin_evidence/pair.json')
    saved_truth = load_certificate(ROOT / 'notebooks/pinn_twin_evidence/truth.json')

    # Candidate polynomials come from floating-point solves, so their low bits can
    # differ across CPUs and BLAS builds. Compare what the proof is about (problem,
    # certified parameters, gap) and require both versions to replay VALID.
    def claim(cert):
        return (cert.kind, cert.problem, tuple(w.theta for w in cert.witnesses), cert.gap)

    assert claim(pair) == claim(saved_pair)
    assert claim(truth) == claim(saved_truth)
    for cert in (pair, truth, saved_pair, saved_truth):
        assert check_certificate(cert).verdict is Verdict.VALID
    assert pair.problem.box == ((Fraction(0), Fraction(1000)),) * 4
    assert pair.problem.target == 0
    assert pair.problem.epsilon == Fraction(1, 1000)
    assert len(pair.problem.sensors) == 5
    assert pair.gap == 1000
    for certificate in (truth, pair):
        assert check_certificate(certificate, depth=4).verdict is Verdict.VALID
    for witness in namespace['report'].details['witnesses']:
        assert Fraction(witness['details']['rho']) / 8 <= pair.problem.epsilon / 10


def test_notebook_has_executed_training_and_figure():
    notebook = json.loads((ROOT / 'notebooks/pinn_twin.ipynb').read_text(encoding='utf-8'))
    code = [c for c in notebook['cells'] if c['cell_type'] == 'code']
    assert all(c['execution_count'] is not None for c in code)
    assert not any(o['output_type'] == 'error' for c in code for o in c['outputs'])
    training = next(c for c in code if 'torch' in c['metadata'].get('tags', []))
    assert 'PINN theta_hat:' in ''.join(
        ''.join(o.get('text', [])) for o in training['outputs'])
    assert any('image/png' in o.get('data', {}) for c in code for o in c['outputs'])
