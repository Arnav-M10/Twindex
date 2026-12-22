"""Translate a Twindex ODE pair certificate into a plain problem for an external
validated integrator (TaylorModels.jl), using only the Python standard library.

This does not import twindex. It reads the certificate's model strings with its own
small parser, so a translation slip in twindex cannot carry over. Every rational
that is not exactly a binary64 number (parameters, constants, initial values,
1/D for the time rescaling) becomes a constant state with an interval initial
value that encloses it; time is rescaled by the least common denominator D of the
measurement times, so every measurement time is an integer.

Usage: python export_problem.py CERT.json OUT.json
"""
import ast
import gzip
import json
import math
import sys
from fractions import Fraction
from functools import reduce


def rat(s):
    return Fraction(str(s))


def poly_of(text, names):
    """Parse +,-,*,integer powers, rational constants into {monomial: Fraction}."""
    def walk(n):
        if isinstance(n, ast.Expression):
            return walk(n.body)
        if isinstance(n, ast.Constant) and type(n.value) is int:
            return {(): Fraction(n.value)}
        if isinstance(n, ast.Name):
            if n.id not in names:
                raise ValueError(f'unknown name {n.id}')
            return {((n.id, 1),): Fraction(1)}
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return {m: -c for m, c in walk(n.operand).items()}
        if isinstance(n, ast.BinOp):
            a = walk(n.left)
            if isinstance(n.op, ast.Pow):
                k = n.right
                if not (isinstance(k, ast.Constant) and type(k.value) is int and k.value >= 0):
                    raise ValueError('only nonnegative integer powers')
                out = {(): Fraction(1)}
                for _ in range(k.value):
                    out = mul(out, a)
                return out
            b = walk(n.right)
            if isinstance(n.op, ast.Add):
                return add(a, b)
            if isinstance(n.op, ast.Sub):
                return add(a, {m: -c for m, c in b.items()})
            if isinstance(n.op, ast.Mult):
                return mul(a, b)
            if isinstance(n.op, ast.Div):
                if any(m for m in b) or not b:
                    raise ValueError('division by a non-constant')
                return {m: c / b[()] for m, c in a.items()}
        raise ValueError(f'unsupported syntax {ast.dump(n)[:60]}')
    return {m: c for m, c in walk(ast.parse(text.strip(), mode='eval')).items() if c}


def rational_code(text, states, env, lit, clock=None):
    """Julia code for a rational expression: constant subexpressions are folded
    exactly; reciprocals of non-constant subexpressions become Julia divisions,
    which TaylorModels.jl evaluates with validated remainders, as it does exp, sin and
    cos. `clock` is the code for the original time t, carried as a state."""
    def walk(n):
        if isinstance(n, ast.Expression):
            return walk(n.body)
        if isinstance(n, ast.Constant) and type(n.value) is int:
            return Fraction(n.value)
        if isinstance(n, ast.Name):
            if n.id in env:
                return env[n.id]
            if n.id in states:
                return f'x[{states.index(n.id) + 1}]'
            if n.id == 't' and clock:
                return clock
            raise ValueError(f'unknown name {n.id}')
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            a = walk(n.operand)
            return -a if isinstance(a, Fraction) else f'(-{a})'
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and len(n.args) == 1
                and n.func.id in ('exp', 'sin', 'cos') and not n.keywords):
            a = walk(n.args[0])
            return f'{n.func.id}({lit(a) if isinstance(a, Fraction) else a})'
        if isinstance(n, ast.BinOp):
            a = walk(n.left)
            if isinstance(n.op, ast.Pow):
                k = n.right
                if isinstance(k, ast.UnaryOp) and isinstance(k.op, ast.USub):
                    k, sign = k.operand, -1
                else:
                    sign = 1
                if not (isinstance(k, ast.Constant) and type(k.value) is int):
                    raise ValueError('only integer powers')
                e = sign * k.value
                if isinstance(a, Fraction):
                    return a ** e
                if e == 0:
                    raise ValueError('zero power of a non-constant')
                return f'({a})^{e}' if e > 0 else f'(1/({a})^{-e})'
            b = walk(n.right)
            if isinstance(a, Fraction) and isinstance(b, Fraction):
                if isinstance(n.op, ast.Add):
                    return a + b
                if isinstance(n.op, ast.Sub):
                    return a - b
                if isinstance(n.op, ast.Mult):
                    return a * b
                if isinstance(n.op, ast.Div):
                    return a / b
            sa = lit(a) if isinstance(a, Fraction) else a
            sb = lit(b) if isinstance(b, Fraction) else b
            op = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/'}.get(type(n.op))
            if op:
                return f'({sa} {op} {sb})'
        raise ValueError(f'unsupported syntax {ast.dump(n)[:60]}')
    out = walk(ast.parse(text.strip(), mode='eval'))
    return lit(out) if isinstance(out, Fraction) else out


def norm(m):
    d = {}
    for v, e in m:
        d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


def add(a, b):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, 0) + c
    return out


def mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = norm(ma + mb)
            out[m] = out.get(m, 0) + ca * cb
    return out


def evaluate(p, env):
    return sum((c * math.prod(env[v] ** e for v, e in m) for m, c in p.items()), Fraction(0))


def down(q):
    f = float(q)
    return f if Fraction(f) <= q else math.nextafter(f, -math.inf)


def up(q):
    f = float(q)
    return f if Fraction(f) >= q else math.nextafter(f, math.inf)


def exact_float(q):
    return Fraction(float(q)) == q and abs(q) < 2**53


def export(cert):
    pr = cert['problem']
    model = pr['model']
    states, params = model['states'], model['params']
    names = set(states) | set(params)
    times = [rat(m[0]) for m in pr['measurements']]
    D = reduce(math.lcm, (t.denominator for t in times), 1)
    eps = rat(pr['epsilon'])
    noise = [rat(v) for v in pr['noise']] if 'noise' in pr else None
    obs = {}
    for k, v in model['observables'].items():
        p = poly_of(v, names)
        if list(p) != [(((v.strip()), 1),)] or p[((v.strip(), 1),)] != 1:
            raise ValueError(f'observable {k} is not a plain state')
        obs[k] = states.index(v.strip())
    try:
        rhs = [poly_of(r, names) for r in model['rhs']]
    except ValueError:
        rhs = None          # rational right-hand side: expression path
    init = [poly_of(s, set(params)) for s in model['initial']]
    out = []
    for theta in (w['theta'] for w in cert['witnesses']):
        env = dict(zip(params, map(rat, theta), strict=True))
        consts = []          # exact rationals carried as constant states

        def lit(q, consts=consts):
            if exact_float(q):
                return repr(float(q))
            consts.append(q)
            return f'x[{len(states) + len(consts)}]'
        scale = Fraction(1, D)
        code = []
        clock = None
        if rhs is None and any(isinstance(n, ast.Name) and n.id == 't' for r in model['rhs']
                               for n in ast.walk(ast.parse(r.strip(), mode='eval'))):
            consts.append(Fraction(0))              # rescaled time s, with s' = 1
            clock = f'({lit(scale)} * x[{len(states) + 1}])'
        if rhs is None:
            for i, r in enumerate(model['rhs']):
                body = rational_code(r, states, env, lit, clock)
                code.append(f'dx[{i + 1}] = {lit(scale)} * {body}' if scale != 1
                            else f'dx[{i + 1}] = {body}')
        for i, p in enumerate(rhs or []):
            terms = []
            for m, c in p.items():
                coef = c * scale
                for v, e in m:
                    if v in env:
                        coef *= env[v] ** e
                factors = [f'x[{states.index(v) + 1}]'
                           for v, e in m if v in states for _ in range(e)]
                if coef == 0:
                    continue
                terms.append('*'.join([lit(coef)] + factors))
            code.append(f'dx[{i + 1}] = ' + (' + '.join(terms) if terms else 'zero(x[1])'))
        x0 = [evaluate(p, env) for p in init]
        nconst = len(consts)
        for j in range(nconst):
            rate = 'one' if clock and j == 0 else 'zero'
            code.append(f'dx[{len(states) + j + 1}] = {rate}(x[1])')
        box = [[down(q).hex(), up(q).hex()] for q in x0 + consts]
        meas = []
        for i, (m, t) in enumerate(zip(pr['measurements'], times, strict=True)):
            b = noise[i] if noise else eps
            y = rat(m[2])
            meas.append({'s': int(t * D), 'state': obs[m[1]] + 1,
                         'lo': up(y - b).hex(), 'hi': down(y + b).hex()})
        out.append({'theta': theta, 'D': D, 'nstates': len(states), 'nvars': len(states) + nconst,
                    'rhs': code, 'box': box, 'measurements': meas})
    return out


def main():
    src, dst = sys.argv[1], sys.argv[2]
    raw = open(src, 'rb').read()
    cert = json.loads(gzip.decompress(raw) if src.endswith('.gz') else raw)
    if cert['kind'] != 'pair_ode':
        raise SystemExit('only pair_ode certificates')
    json.dump(export(cert), open(dst, 'w'), indent=1)


if __name__ == '__main__':
    main()
