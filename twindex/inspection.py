"""Certificate inspection (untrusted presentation; every verdict is freshly replayed)."""
from hashlib import sha256
from typing import Any

from .checker import check_certificate
from .results import canonical_certificate

# Mirrors docs/architecture.md. No theorem assignment participates in replay.
THEOREMS = {
    'witness': ['1', '2'], 'pair': ['1', '2'],
    'box': ['3', '3′', '6', 'Corollary 7'], 'paving': ['4', '5', '8'],
    'witness2': ['9'], 'pair2': ['9'],
    'witness_heat': ['10'], 'pair_heat': ['10'],
    'witness_ode': ['11', '12'], 'pair_ode': ['11', '12'],
    'box_ode': ['11', '12', '14', '17'], 'paving_ode': ['11', '12', '14', '17'],
}


def inspect_certificate(certificate: dict[str, Any], *, depth: int = 6) -> dict[str, Any]:
    """Describe declared assumptions and the fresh check, including invalid input.

    A digest is an identity check, not a proof or provenance guarantee. Theorems
    are dependencies for the kind, not evidence that an invalid input meets them.
    """
    snapshot = canonical_certificate(certificate)
    # Work from a single JSON snapshot for both the digest and exact replay.
    import json
    cert = json.loads(snapshot)
    replay = check_certificate(cert, depth)
    obj = cert if isinstance(cert, dict) else {}
    kind = obj.get('kind')
    problem = obj.get('problem', {})
    if not isinstance(problem, dict):
        problem = {}
    model = problem.get('model')
    if model is None and obj.get('version') == 1:
        model = {'coefficient_degree': 3, 'source': ['1'],
                 'nonlinearity': [{'power': 3, 'coefficient': '1'}], 'boundary': ['0', '0']}
    observables = model.get('observables') if isinstance(model, dict) else None
    return {
        'kind': kind,
        'theorem_ids': THEOREMS.get(kind, []) if isinstance(kind, str) else [],
        'theorem_reference': 'docs/THEORY.md; dependencies from docs/architecture.md',
        'assumptions': {
            'model': model, 'prior': problem.get('box'), 'target': problem.get('target', 0),
            'noise': {'source': 'problem.noise' if 'noise' in problem else 'problem.epsilon',
                      'bounds': problem.get('noise', problem.get('epsilon')),
                      'epsilon': problem.get('epsilon'),
                      'interpretation': 'Declared bounded noise; physical validity is assumed.'},
            'observables': observables if observables is not None else 'point values of u',
            'sensors': problem.get('sensors'), 'data': problem.get('data'),
            'measurements': problem.get('measurements'),
        },
        'claimed_quantities': obj.get('claim', {}),
        'local_box': obj.get('box'), 'transform': obj.get('transform'),
        'provenance': obj.get('provenance'),
        'replay': replay.to_dict(), 'depth': depth,
        'sha256': sha256(snapshot).hexdigest(),
        'hash_encoding': 'canonical UTF-8 JSON; sorted keys, compact separators, ASCII escapes',
    }
