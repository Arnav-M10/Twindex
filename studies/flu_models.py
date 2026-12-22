"""Does a richer epidemic model explain the 1978 school influenza data? Up to four parameters.

  sir    S' = -beta S I, I' = beta S I - gamma I; I is in bed (sir_paving.py)
  sir_i0 the same with the number in bed on day 0 free
  sat    saturated incidence beta S I / (1 + alpha I), a rational model
  sibr   infectious pupils are not yet in bed: B' = gamma I - delta B, B is in bed; one
         infectious pupil on day 0
  sibr4  the same with the number infectious on day 0 free

Run: PYTHONPATH=.:studies python studies/flu_models.py model b order workers [preview]
     [widest]          bisect the relatively widest side; only prints the count
     [keep=margin]     two-sided: keep beta within margin * gap of the certified twins
Writes studies/results/real_data_runs/flu_models/<model>_b<b>_order<Q>.json.gz.
"""
import json
import math
import sys
from fractions import Fraction

import sir_paving as sir
from order_search import pave, save, summary

from twindex.ode import ODEModel, ODEProblem

F = Fraction
OUT = sir.OUT.parent / 'flu_models'
SIBR = ['-beta*S*I', 'beta*S*I - gamma*I', 'gamma*I - delta*B']
MODELS = {
    'sir': (sir.MODEL, sir.BOX),
    'sir_i0': (ODEModel(['S', 'I'], ['beta', 'gamma', 'i0'],
                        ['-beta*S*I', 'beta*S*I - gamma*I'], ['1 - i0/763', 'i0/763'],
                        {'I': 'I'}), (*sir.BOX, (F(1), F(10)))),
    'sat': (ODEModel(['S', 'I'], ['beta', 'gamma', 'alpha'],
                     ['-beta*S*I/(1 + alpha*I)', 'beta*S*I/(1 + alpha*I) - gamma*I'],
                     ['760/763', '3/763'], {'I': 'I'}), (*sir.BOX, (F(0), F(2)))),
    'sibr': (ODEModel(['S', 'I', 'B'], ['beta', 'gamma', 'delta'], SIBR,
                      ['759/763', '1/763', '3/763'], {'I': 'B'}),
             ((F(1), F(6)), (F(1, 5), F(3)), (F(1, 10), F(2)))),
    'sibr4': (ODEModel(['S', 'I', 'B'], ['beta', 'gamma', 'delta', 'i0'], SIBR,
                       ['(760 - i0)/763', 'i0/763', '3/763'], {'I': 'B'}),
              ((F(1), F(6)), (F(1, 5), F(3)), (F(1, 10), F(2)), (F(1, 10), F(10)))),
    # Mean infectious period 1/2 to 5 days, mean time in bed 1 to 5 days, 1 to 5 infectious.
    'sibr4s': (None, ((F(1), F(6)), (F(1, 5), F(2)), (F(1, 5), F(1)), (F(1), F(5)))),
}
MODELS['sibr4s'] = (MODELS['sibr4'][0], MODELS['sibr4s'][1])


def problem(name, b, target=0):
    model, box = MODELS[name]
    data = [(F(t + 1), 'I', F(v, sir.PUPILS)) for t, v in enumerate(sir.DATA)]
    return ODEProblem(model, data, F(b) / sir.PUPILS, box, target)


def options(preview=False, widest=False):
    return {'meshes': (4, 8, 16, 32), 'preview': preview, 'widest': widest}


def slab(name, b, margin):
    """The certified twins' interval of the target, widened by margin times their gap."""
    path = sir.OUT / f'b{b}/pair/certificate.json'
    ends = sorted(F(w['theta'][0]) for w in json.loads(path.read_text())['witnesses'])
    pad = (ends[1] - ends[0]) * margin
    return (F(math.floor((ends[0] - pad) * 10 ** 5), 10 ** 5),
            F(math.ceil((ends[1] + pad) * 10 ** 5), 10 ** 5))


def main():
    name, b, order, workers = sys.argv[1], F(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    preview, widest = 'preview' in sys.argv[5:], 'widest' in sys.argv[5:]
    margin = next((F(a[5:]) for a in sys.argv[5:] if a.startswith('keep=')), None)
    keep = slab(name, sys.argv[2], margin) if margin else None
    pr = problem(name, b)
    out = pave(problem, (name, b), order, options(preview, widest), workers, keep,
               limit=95 if preview else 1e9)
    summary(f'{name} b {b} order {order}', out)
    if not (preview or widest):
        save(pr, out, OUT / f'{name}_b{sys.argv[2].replace("/", "_")}_order{order}.json.gz')


if __name__ == '__main__':
    main()
