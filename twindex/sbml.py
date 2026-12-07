"""Import a subset of SBML as a Twindex ODE model file. Requires ``twindex[sbml]``.

Supported: constant compartments, species (concentration or amount), global and
local parameters, reactions with constant stoichiometry and kinetic laws built
from + - * /, integer powers, exp, sin and cos, and the SBML symbol ``time``
(as ``t``: smooth time-dependent inputs such as ``exp(-k*time)``); function
definitions, initial assignments and assignment rules are expanded first.
Everything else (events, rate rules, delays, piecewise, variable compartments
or stoichiometry) is refused with a message naming it, never approximated.

The importer is untrusted convenience: it writes a model file that you can read
and edit. Certificates are checked against that model file, not the SBML.
"""
from __future__ import annotations

import re
from fractions import Fraction

__all__ = ['SBMLError', 'sbml_to_model']


class SBMLError(ValueError):
    """The SBML file uses something outside the supported subset."""


def _exact(value: float) -> str:
    if value != value or value in (float('inf'), float('-inf')):
        raise SBMLError(f'non-finite numeric value {value!r}')
    q = Fraction(repr(float(value)))  # the shortest decimal that round-trips
    return str(q.numerator) if q.denominator == 1 else f'{q.numerator}/{q.denominator}'


def sbml_to_model(path, *, params=None, observe=None, values=None, rename=None):
    """Return ``(model, notes)``: a Twindex model dict (with a "prior") and notes to print.

    ``params`` names the global parameters left free (default: every constant
    global parameter); all others are fixed at their SBML values. ``observe``
    names the observed species (default: all).

    ``values`` overrides SBML values (parameters, species initial values) with
    exact numbers, or species initial values with a parameter name; ``rename``
    gives free parameters new names in the output. Both are used by PEtab
    import (condition tables). Initial assignments are kept symbolic, so an
    initial value may depend on free parameters.
    """
    values = dict(values or {})
    rename = dict(rename or {})
    try:
        import libsbml
    except ImportError as error:
        raise ImportError("SBML import needs python-libsbml: pip install 'twindex[sbml]'",
                          name='libsbml') from error
    doc = libsbml.readSBMLFromFile(str(path))
    errors = [doc.getError(i) for i in range(doc.getNumErrors())]
    fatal = [e for e in errors if e.getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    if fatal:
        raise SBMLError(f'{path}: {fatal[0].getMessage().strip()}')
    for option in ('expandFunctionDefinitions',):
        props = libsbml.ConversionProperties()
        props.addOption(option, True)
        if doc.convert(props) != libsbml.LIBSBML_OPERATION_SUCCESS:
            raise SBMLError(f'could not apply SBML conversion {option}')
    m = doc.getModel()
    if m is None:
        raise SBMLError('the file contains no model')
    if any(x.getId() == 't' for group in (m.getListOfSpecies(), m.getListOfParameters(),
                                          m.getListOfCompartments()) for x in group):
        raise SBMLError("the model has an identifier 't', which Twindex reserves for time")
    for count, what in ((m.getNumEvents(), 'events'), (m.getNumConstraints(), 'constraints')):
        if count:
            raise SBMLError(f'the model uses {what}, which the importer does not support')
    initial_math = {a.getSymbol(): a.getMath() for a in m.getListOfInitialAssignments()
                    if a.getSymbol() not in values}
    assigned = {}  # assignment rules are inlined as expressions
    for rule in m.getListOfRules():
        if not rule.isAssignment():
            kind = 'rate' if rule.isRate() else 'algebraic'
            raise SBMLError(f'the model uses a {kind} rule (for {rule.getVariable()!r}), '
                            'which the importer does not support')
        assigned[rule.getVariable()] = rule.getMath()
    # A constant parameter with an initial assignment equals that expression.
    for p in m.getListOfParameters():
        if p.getId() in initial_math and p.getId() not in assigned:
            assigned[p.getId()] = initial_math.pop(p.getId())

    volume = {}
    for c in m.getListOfCompartments():
        if not c.getConstant():
            raise SBMLError(f'compartment {c.getId()!r} is not constant')
        if c.getId() in initial_math:
            raise SBMLError(f'compartment {c.getId()!r} has an initial assignment')
        volume[c.getId()] = values.get(c.getId()) or _exact(c.getSize() if c.isSetSize()
                                                             else 1.0)

    fixed: dict[str, str] = {}  # identifier -> exact constant substituted into formulas
    states, initial, scale, deferred = [], [], {}, {}
    for s in m.getListOfSpecies():
        sid = s.getId()
        if sid in assigned:
            continue
        size = Fraction(volume[s.getCompartment()])
        override = values.get(sid)
        if override is not None or sid in initial_math:
            if s.getConstant() or s.getBoundaryCondition():
                if override is None or not _is_number(override):
                    raise SBMLError(f'constant species {sid!r} needs a numeric value')
                fixed[sid] = override
                continue
            states.append(sid)
            if override is None:
                deferred[sid] = initial_math[sid]
            initial.append(override)        # replaced below if deferred
            scale[sid] = None if s.getHasOnlySubstanceUnits() else size
            continue
        if s.isSetInitialConcentration():
            conc = Fraction(_exact(s.getInitialConcentration()))
            amount = conc * size
        elif s.isSetInitialAmount():
            amount = Fraction(_exact(s.getInitialAmount()))
            conc = amount / size
        else:
            raise SBMLError(f'species {sid!r} has no numeric initial value')
        in_amounts = s.getHasOnlySubstanceUnits()
        value = amount if in_amounts else conc
        if s.getConstant() or s.getBoundaryCondition():
            fixed[sid] = str(value)
            continue
        states.append(sid)
        initial.append(str(value))
        scale[sid] = None if in_amounts else size  # concentration: d[S]/dt = flux / V
    if not states:
        raise SBMLError('the model has no species that change over time')

    globals_ = {p.getId(): p for p in m.getListOfParameters() if p.getId() not in assigned}
    exponents = _exponent_names(m, libsbml)
    for pid, p in globals_.items():
        if not p.getConstant():
            raise SBMLError(f'parameter {pid!r} is not constant (changed by a rule)')
        if not p.isSetValue() and pid not in values:
            raise SBMLError(f'parameter {pid!r} has no value')
    # Parameters local to a reaction are offered as REACTION_PARAM (fixed by default).
    locals_ = {}
    for r in m.getListOfReactions():
        law = r.getKineticLaw()
        for lp in ([] if law is None else
                   list(law.getListOfLocalParameters()) + list(law.getListOfParameters())):
            locals_[f'{r.getId()}_{lp.getId()}'] = (r.getId(), lp)
    free = ([p for p in globals_ if p not in exponents] if params is None
            else list(params))
    for name in free:
        if name in locals_ and locals_[name][1].getId() in exponents:
            raise SBMLError(f'{name!r} is used as an exponent, so it cannot be free')
    for pid in exponents & set(free):
        raise SBMLError(f'{pid!r} is used as an exponent, so it cannot be a free parameter '
                        '(leave it out of --params for SBML; --fix it for PEtab)')
    for pid in exponents & set(globals_):
        value = globals_[pid].getValue()
        if value != int(value):
            raise SBMLError(f'exponent parameter {pid!r} = {value} is not an integer; '
                            'only integer powers are supported')
    extra = {v for v in values.values() if not _is_number(v)}  # names used as initials
    for pid in free:
        if pid not in globals_ and pid not in locals_ and pid not in extra:
            raise SBMLError(f'{pid!r} is not a global parameter or REACTION_PARAM local '
                            f'parameter (global: {", ".join(globals_) or "none"}; '
                            f'local: {", ".join(locals_) or "none"})')
    for pid, p in globals_.items():
        if pid not in free:
            fixed[pid] = values.get(pid) or _exact(p.getValue())
    fixed.update(volume)
    # Initial assignments may name other species: those mean their initial values.
    at_start = {sid: initial[i] for i, sid in enumerate(states) if sid not in deferred}
    for sid, math in deferred.items():
        initial[states.index(sid)] = _formula(math, {**fixed, **at_start}, libsbml, assigned)

    flux = {sid: [] for sid in states}
    for r in m.getListOfReactions():
        law = r.getKineticLaw()
        if law is None or law.getMath() is None:
            raise SBMLError(f'reaction {r.getId()!r} has no kinetic law')
        local = {lp.getId(): (f'{r.getId()}_{lp.getId()}' if f'{r.getId()}_{lp.getId()}'
                              in free else _exact(lp.getValue()))
                 for lp in list(law.getListOfLocalParameters()) + list(law.getListOfParameters())}
        rate = _formula(law.getMath(), {**fixed, **local}, libsbml, assigned)
        for refs, sign in ((r.getListOfReactants(), -1), (r.getListOfProducts(), 1)):
            for ref in refs:
                if ref.isSetStoichiometryMath() or ref.getId() in assigned:
                    raise SBMLError(f'reaction {r.getId()!r} has variable stoichiometry')
                if ref.getSpecies() in flux:
                    coef = Fraction(_exact(ref.getStoichiometry())) * sign
                    term = (f'({rate})' if abs(coef) == 1 else f'({abs(coef)})*({rate})')
                    flux[ref.getSpecies()].append(('- ' if coef < 0 else '+ ') + term)
        if any(md.getSpecies() not in flux and md.getSpecies() not in fixed
               and md.getSpecies() not in assigned for md in r.getListOfModifiers()):
            raise SBMLError(f'reaction {r.getId()!r} has an unknown modifier')

    rhs = []
    for sid in states:
        total = ' '.join(flux[sid]).removeprefix('+ ') or '0'
        rhs.append(total if scale[sid] in (None, 1) else f'({total})/({scale[sid]})')
    observed = states if observe is None else list(observe)
    for name in observed:
        if name not in states:
            raise SBMLError(f'cannot observe {name!r}; dynamic species: {", ".join(states)}')
    prior, notes = {}, []
    for pid in free:
        if pid in extra and pid not in globals_ and pid not in locals_:
            continue
        source = globals_[pid] if pid in globals_ else locals_[pid][1]
        if not source.isSetValue():
            continue
        v = Fraction(_exact(source.getValue()))
        if v > 0:
            prior[pid] = [str(v / 10), str(v * 10)]
    guessed = [p for p in free if p in prior]
    if guessed:
        notes.append('Prior ranges were GUESSED as [value/10, value*10] from the SBML '
                     f'parameter values for {", ".join(guessed)}. Edit "prior" in the model '
                     'file or pass --box: the certificate is only as meaningful as the prior.')
    missing = [p for p in free if p not in prior]
    if missing:
        notes.append(f'No prior guessed for {", ".join(missing)} (value not positive): '
                     'pass --box for these.')
    if not free and locals_:
        notes.append('No free parameters: this model keeps its parameters inside reactions. '
                     'Choose some with --params, e.g. --params '
                     + ','.join(list(locals_)[:2]) + f' ({len(locals_)} available).')
    if assigned:
        notes.append('Inlined assignment rules: ' + ', '.join(sorted(assigned)) + '.')
    if fixed.keys() - volume.keys():
        notes.append('Fixed at their SBML values: '
                     + ', '.join(sorted(fixed.keys() - volume.keys())) + '.')
    if rename:
        pattern = re.compile(r'\b(' + '|'.join(map(re.escape, rename)) + r')\b')

        def swap(text):
            return pattern.sub(lambda match: rename[match.group(1)], text)
        rhs, initial = [swap(r) for r in rhs], [swap(v) for v in initial]
        free = [rename.get(p, p) for p in free]
        prior = {rename.get(k, k): v for k, v in prior.items()}
    model = {'states': states, 'params': free, 'rhs': rhs, 'initial': initial,
             'observables': {name: name for name in observed}, 'prior': prior}
    return model, notes


def _is_number(text) -> bool:
    try:
        Fraction(str(text))
    except (ValueError, ZeroDivisionError):
        return False
    return True


def _exponent_names(m, libsbml):
    """Identifiers used as exponents anywhere in kinetic laws or assignment rules."""
    found = set()

    def walk(node):
        if node is None:
            return
        if node.getType() in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER) and \
                node.getNumChildren() == 2 and node.getChild(1).getType() == libsbml.AST_NAME:
            found.add(node.getChild(1).getName())
        for i in range(node.getNumChildren()):
            walk(node.getChild(i))

    for r in m.getListOfReactions():
        if r.getKineticLaw() is not None:
            walk(r.getKineticLaw().getMath())
    for rule in m.getListOfRules():
        walk(rule.getMath())
    return found


def _formula(node, fixed, libsbml, assigned=None, _stack=()):
    """Translate a libsbml AST into a Twindex expression string, or refuse."""
    assigned = assigned or {}
    t = node.getType()
    kids = [node.getChild(i) for i in range(node.getNumChildren())]

    def sub(k):
        text = _formula(k, fixed, libsbml, assigned, _stack)
        return text if text.isidentifier() or text.isdigit() else f'({text})'

    if t == libsbml.AST_NAME:
        name = node.getName()
        if name in fixed:
            value = fixed[name]
            return value if value.lstrip('-').isidentifier() or value.isdigit() else f'({value})'
        if name in assigned:
            if name in _stack:
                raise SBMLError(f'assignment rules are circular through {name!r}')
            return f'({_formula(assigned[name], fixed, libsbml, assigned, _stack + (name,))})'
        return name
    if t == libsbml.AST_NAME_TIME:
        return 't'      # Twindex models name time t (smooth inputs; no switches)
    if t == libsbml.AST_INTEGER:
        return str(node.getInteger())
    if t in (libsbml.AST_REAL, libsbml.AST_REAL_E):
        return f'({_exact(node.getReal())})'
    if t == libsbml.AST_RATIONAL:
        return f'({node.getNumerator()}/{node.getDenominator()})'
    if t == libsbml.AST_PLUS:
        return ' + '.join(sub(k) for k in kids) or '0'
    if t == libsbml.AST_TIMES:
        factors = [sub(k) for k in kids]
        return '*'.join(f for f in factors if f != '1') or '1'
    if t == libsbml.AST_MINUS:
        return f'-{sub(kids[0])}' if len(kids) == 1 else f'{sub(kids[0])} - {sub(kids[1])}'
    if t == libsbml.AST_DIVIDE:
        return f'{sub(kids[0])}/{sub(kids[1])}'
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        exponent = kids[1]
        if exponent.getType() == libsbml.AST_NAME and exponent.getName() in fixed:
            value = Fraction(fixed[exponent.getName()])
            value = int(value) if value.denominator == 1 else None
        else:
            value = (exponent.getInteger() if exponent.getType() == libsbml.AST_INTEGER
                     else exponent.getReal()
                     if exponent.getType() in (libsbml.AST_REAL, libsbml.AST_REAL_E) else None)
        if value is None or value != int(value):
            raise SBMLError('only integer powers are supported, found '
                            f'{libsbml.formulaToL3String(node)!r}')
        return f'{sub(kids[0])}**{int(value)}' if value >= 0 else \
            f'{sub(kids[0])}**({int(value)})'
    names = {libsbml.AST_FUNCTION_EXP: 'exp', libsbml.AST_FUNCTION_SIN: 'sin',
             libsbml.AST_FUNCTION_COS: 'cos'}
    if t in names:
        return f'{names[t]}{sub(kids[0])}'
    hint = (' (a transcendental constant has no exact value; replace it with a parameter '
            'or a rational)' if t in (libsbml.AST_FUNCTION_LN, libsbml.AST_FUNCTION_LOG) else '')
    raise SBMLError('unsupported math in a kinetic law: '
                    f'{libsbml.formulaToL3String(node)!r}{hint}')
