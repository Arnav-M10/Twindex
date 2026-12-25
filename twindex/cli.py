"""Command line replay and untrusted certificate generation."""
import argparse
import gzip
import json
import os
from decimal import Decimal
from fractions import Fraction
from importlib.resources import files

from . import __version__
from .certificate import (
    MAX_CERTIFICATE_BYTES,
    CertificateError,
    dump_certificate,
    load_certificate,
)
from .certificate_files import read_certificate_file
from .checker import Report, Verdict


def main(argv=None):
    parser = argparse.ArgumentParser(prog="twindex")
    parser.add_argument("--version", action="version", version=f"twindex {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("check", help="replay certificates using exact arithmetic")
    check.add_argument("files", nargs="+")
    check.add_argument("--depth", type=int, default=6)
    check.add_argument("--max-megabytes", type=int, metavar="N",
                       help="accept files of up to N MB of JSON text (default 64; the limit "
                            "guards against hostile files)")
    check.add_argument("--workers", type=int, metavar="N",
                       help="processes for certificates with many boxes (default: all cores)")
    check.add_argument("--json", action="store_true")
    inspect = commands.add_parser(
        "inspect", help="show assumptions, theorem dependencies and fresh replay")
    inspect.add_argument("certificate")
    inspect.add_argument("--depth", type=int, default=6)
    inspect.add_argument("--json", action="store_true")
    example = commands.add_parser("example", help="print a bundled certificate")
    example.add_argument("name")
    search = commands.add_parser("search", help="generate a locally searched theta=500 pair")
    search.add_argument("--output", required=True)
    search.add_argument("--epsilon", default="1/1000")
    search.add_argument("--n", type=int, default=48)
    search.add_argument("--rounds", type=int, default=3)
    paving = commands.add_parser("sivia", help="generate a certified adaptive paving")
    paving.add_argument("problem", help="certificate file supplying the problem instance")
    paving.add_argument("--output", required=True)
    paving.add_argument("--max-leaves", type=int, default=64)
    paving.add_argument("--min-width", default="1/100")
    paving.add_argument("--n", type=int, default=32)
    paving.add_argument("--depth", type=int, default=6)
    paving.add_argument("--mode", choices=("auto", "monotone", "affine", "plain"), default="auto")
    audit_parser = commands.add_parser("audit", help="certify ambiguity from measured x,y CSV")
    audit_parser.add_argument("--data", required=True, help="CSV with exact x,y columns")
    audit_parser.add_argument("--epsilon", required=True)
    audit_parser.add_argument("--prior", action="append", required=True,
                              help="lo,hi; repeat or broadcast")
    audit_parser.add_argument("--target", type=int, default=0)
    audit_parser.add_argument("--degree", type=int, default=3)
    audit_parser.add_argument("--source", default="1",
                              help="monomial coefficients, comma separated")
    audit_parser.add_argument("--power", action="append",
                              help="odd power:coefficient; repeat for a sum")
    audit_parser.add_argument("--estimate", help="comma separated parameter estimate")
    audit_parser.add_argument("--output", required=True,
                              help="directory for seed.json and pair.json")
    audit_parser.add_argument("--n", type=int, default=32)
    audit_parser.add_argument("--rounds", type=int, default=3)
    audit_parser.add_argument("--depth", type=int, default=6)
    general = commands.add_parser(
        "audit-model", help="numerical audit of a Python forward map "
                            "(imports and RUNS your module; use only code you trust)")
    general.add_argument("forward", help="module:function (imports and runs your Python code)")
    general.add_argument("--data", required=True, help="JSON file containing a measurement vector")
    general.add_argument("--prior", action="append", required=True, help="lo,hi; one per parameter")
    general.add_argument("--epsilon", "--eps", required=True,
                         help="positive bound, or comma separated per-measurement bounds")
    general.add_argument("--estimate", help="comma separated parameter estimate")
    general.add_argument("--starts", type=int, default=4)
    general.add_argument("--seed", type=int, default=0)
    general.add_argument("--max-iter", type=int, default=200)
    general.add_argument("--output", required=True,
                         help="numerical report JSON (not a certificate)")
    report_parser = commands.add_parser('report', help='replay a certificate into Markdown + PNG')
    report_parser.add_argument('certificate')
    report_parser.add_argument('--output', required=True)
    report_parser.add_argument('--depth', type=int, default=6)
    ode_parser = commands.add_parser(
        'ode', help='can the data pin down a parameter? fit, seek twins, certify',
        description=('Fit an ODE model to measurements, look for two very different '
                     'parameter sets that both fit within the noise bound ("twins"), '
                     'and write an exact certificate anyone can re-check.'),
        epilog=('example:\n  twindex ode model.json data.csv --eps 1/100 \\\n'
                '      --box k10=0,1 --box k12=0,1 --box k21=0,1 --target k10\n\n'
                'Exit code 0: proved (VALID); 1: disproved or bad input; '
                '2: undecided (INCONCLUSIVE).'),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ode_parser.add_argument('model', help='model JSON: states, params, rhs, initial, observables')
    ode_parser.add_argument('data', help='CSV with columns t,observable,y (exact decimals or a/b)')
    ode_parser.add_argument('--eps', '--epsilon',
                            help='noise bound: every measurement is within +-EPS of the truth '
                                 '(omit when the CSV has a per-row "noise" column)')
    ode_parser.add_argument('--box', action='append', default=[], metavar='NAME=LO,HI',
                            help='prior range for one parameter; needed for each parameter '
                                 'not in the model file\'s "prior"')
    ode_parser.add_argument('--target', required=True,
                            help='the parameter whose uncertainty you want certified, '
                                 'or "all" for a one-line verdict per parameter')
    ode_parser.add_argument('--estimate', metavar='V1,V2,...',
                            help='optional starting values in model parameter order')
    ode_parser.add_argument('--output', default='twindex-out',
                            help='folder for certificate, report and plot (default: twindex-out)')
    ode_parser.add_argument('--starts', type=int, default=2,
                            help='numerical fitting restarts (more = slower, more thorough)')
    ode_parser.add_argument('--max-iter', type=int, default=60,
                            help='optimizer iterations per start')
    ode_parser.add_argument('--seed', type=int, default=0, help='random seed for the search')
    ode_parser.add_argument('--depth', type=int, default=6,
                            help='exact-bound subdivision depth (higher = tighter, slower)')
    best = commands.add_parser(
        'best-fit', help='how well can the model fit at best? proved lower and upper limits',
        description='Prove the smallest worst-case misfit that any parameters in the box reach: '
                    'one certificate shows that nothing fits better, another that the parameters '
                    'found do fit that well. With noise bounds, this decides whether the model '
                    'can explain the data at all.',
        epilog='example:\n  twindex template sir\n  twindex best-fit sir/model.json '
               'sir/data.csv --digits 4\n\nExit code 0: both limits proved; 2: not.',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    best.add_argument('model', help='model JSON, as for `twindex ode`')
    best.add_argument('data', help='CSV with columns t,observable,y (and optionally noise)')
    best.add_argument('--eps', '--epsilon', help='noise bound; without it (and without a "noise" '
                      'column) misfits are in the units of the data')
    best.add_argument('--box', action='append', default=[], metavar='NAME=LO,HI',
                      help='range of one parameter (overrides the "prior" of the model file)')
    best.add_argument('--versus', metavar='MODEL', help='a second model for the same data: '
                      'prove which of the two can fit better')
    best.add_argument('--digits', type=int, default=3, help='digits to prove (default 3)')
    best.add_argument('--workers', type=int, help='processes (default: all cores)')
    best.add_argument('--max-seconds', type=float, default=3600)
    best.add_argument('--seed', type=int, default=0)
    best.add_argument('--quiet', action='store_true', help='no progress lines')
    best.add_argument('--output', default='twindex-out', help='folder for the certificates')
    span = commands.add_parser(
        'range', help='between which values must a parameter lie? proved from both sides',
        description='Prove the range of one parameter over all parameter sets in the box that fit '
                    'the data within the noise bounds. One certificate shows that nothing outside '
                    'the range fits, another shows two parameter sets that fit near its two ends.',
        epilog='example:\n  twindex template flu\n  twindex range flu/model.json flu/data.csv '
               '--eps 40 --target beta\n\nExit code 0: proved; 2: not.',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    span.add_argument('model', help='model JSON, as for `twindex ode`')
    span.add_argument('data', help='CSV with columns t,observable,y (and optionally noise)')
    span.add_argument('--target', required=True, help='the parameter')
    span.add_argument('--eps', '--epsilon', help='noise bound, unless the CSV has a "noise" column')
    span.add_argument('--box', action='append', default=[], metavar='NAME=LO,HI',
                      help='range of one parameter (overrides the "prior" of the model file)')
    span.add_argument('--digits', type=int, default=3,
                      help='how close the two proofs come (default 3)')
    span.add_argument('--workers', type=int, help='processes (default: all cores)')
    span.add_argument('--max-seconds', type=float, default=3600)
    span.add_argument('--quiet', action='store_true', help='no progress lines')
    span.add_argument('--output', default='twindex-out', help='folder for the certificates')
    sbml = commands.add_parser(
        'import-sbml', help='convert an SBML model (supported subset) into a model file',
        description='Write a Twindex model file from SBML: species, parameters and reactions '
                    'with mass-action or rational kinetic laws. Events, rules and other '
                    'unsupported constructs are refused, never approximated. Needs '
                    "pip install 'twindex[sbml]'.")
    sbml.add_argument('sbml', help='the SBML file (.xml or .sbml)')
    sbml.add_argument('--params', metavar='P1,P2', help='free parameters (default: all global '
                      'parameters); the rest are fixed at their SBML values')
    sbml.add_argument('--observe', metavar='S1,S2', help='observed species (default: all)')
    sbml.add_argument('--output', default='model.json', help='model file to write')
    petab = commands.add_parser(
        'import-petab', help='convert a PEtab problem (model + data) for `twindex ode`',
        description='Write model.json and data.csv from a PEtab v1 problem (problem.yaml), for '
                    'one simulation condition. Estimated parameters become free, with the '
                    'PEtab bounds as their prior; the rest are fixed at nominal values. '
                    'PEtab gives a noise standard deviation; Twindex needs a hard bound, so '
                    "choose --eps or --sigmas. Needs pip install 'twindex[petab]'.")
    petab.add_argument('problem', help='the PEtab problem file (problem.yaml)')
    petab.add_argument('--condition', help='simulation condition id (needed if there are '
                       'several)')
    noise = petab.add_mutually_exclusive_group(required=True)
    noise.add_argument('--eps', help='noise bound for every measurement, in the observable\'s '
                       'transformed units (log10 units for log10 observables)')
    noise.add_argument('--sigmas', help='noise bound = this many PEtab standard deviations '
                       '(noise formula at nominal values)')
    petab.add_argument('--fix', metavar='P1,P2', help='estimated parameters to hold at their '
                       'nominal values (e.g. a Hill exponent, which must be fixed)')
    petab.add_argument('--output', default='.', help='folder for model.json and data.csv')
    template = commands.add_parser(
        'template', help='write a ready-made ODE example (model + data) to try `twindex ode`',
        description='With no name, list the templates. With a name, write model.json and '
                    'data.csv and print the exact `twindex ode` command to run on them.')
    template.add_argument('name', nargs='?', help='template name (omit to list them)')
    template.add_argument('--output', help='folder to write into (default: ./NAME)')
    ode_paving = commands.add_parser('ode-sivia', help='certify a full-prior ODE upper bound')
    ode_paving.add_argument('certificate', help='ODE witness/pair supplying the exact problem')
    ode_paving.add_argument('--output', required=True)
    ode_paving.add_argument('--max-leaves', type=int, default=64)
    ode_paving.add_argument('--min-width', default='1/100')
    ode_paving.add_argument('--depth', type=int, default=6)
    from .branching import POLICIES
    ode_paving.add_argument('--branching-policy', choices=POLICIES, default='widest')
    args = parser.parse_args(argv)
    if args.command == 'inspect':
        if args.depth < 0:
            parser.error('--depth must be nonnegative')
        from .inspection import inspect_certificate
        try:
            result = inspect_certificate(read_certificate_file(args.certificate), depth=args.depth)
        except (OSError, CertificateError) as error:
            result = {'kind': None, 'theorem_ids': [], 'sha256': None,
                      'replay': Report(Verdict.INVALID, (str(error),)).to_dict()}
        if args.json:
            print(json.dumps(result, indent=2))
        else:
            print(f"Kind: {result['kind']}")
            print(f"Theorem dependencies: {', '.join(result['theorem_ids']) or 'unknown'}")
            print('Assumptions: ' + json.dumps(result.get('assumptions'), indent=2))
            print('Claimed quantities: ' + json.dumps(result.get('claimed_quantities')))
            replay = result['replay']
            print(f"Fresh replay: {replay['verdict']} ({replay['code']})")
            print('Reasons: ' + json.dumps(replay['reasons']))
            print(f"SHA256 (canonical JSON): {result['sha256']}")
        verdict = result['replay']['verdict']
        return 0 if verdict == 'VALID' else 1 if verdict == 'INVALID' else 2

    if args.command == 'ode-sivia':
        from pathlib import Path

        from .ode import parse_certificate_ode
        from .search_ode_bounds import sivia_ode
        try:
            _, problem, _, _ = parse_certificate_ode(read_certificate_file(args.certificate))
            cert, replay = sivia_ode(problem, max_leaves=args.max_leaves,
                                     min_width=args.min_width, depth=args.depth,
                                     telemetry=Path(args.output).parent / 'search_telemetry.json',
                                     branching_policy=args.branching_policy)
            Path(args.output).write_text(json.dumps(cert, indent=2) + '\n')
        except (ValueError, RuntimeError, OSError, ImportError) as error:
            print(f'ODE upper-bound generation failed: {error}')
            return 2
        print(f'{replay.verdict.value}: U = {replay.details["upper"]}; '
              f'hull = {replay.details["hull"]}; empty = {replay.details["empty"]}')
        return 0

    if args.command == 'import-sbml':
        from .sbml import sbml_to_model
        try:
            model, notes = sbml_to_model(
                args.sbml, params=None if args.params is None else args.params.split(','),
                observe=None if args.observe is None else args.observe.split(','))
            with open(args.output, 'w') as handle:
                handle.write(json.dumps(model, indent=2) + '\n')
        except (ValueError, OSError, ImportError) as error:
            print(f'SBML import failed: {describe_error(error)}')
            return 2
        print(f"Wrote {args.output}: {len(model['states'])} states "
              f"({', '.join(model['states'])}), free parameters: "
              f"{', '.join(model['params']) or 'none'}.")
        for note in notes:
            print(f'  {note}')
        print('Read the model file before trusting results: certificates are about it, '
              'not about the SBML.')
        return 0
    if args.command == 'import-petab':
        return run_import_petab(args)
    if args.command == 'template':
        return run_template(args.name, args.output)
    if args.command == 'best-fit':
        return run_best_fit(args)
    if args.command == 'range':
        return run_range(args)
    if args.command == 'ode':
        from .identify import identify_ode, read_ode_data
        try:
            model, bounds, start = read_inputs(args)
            if args.target != 'all' and args.target not in model.params:
                raise ValueError(f'--target {args.target!r} is not a model parameter '
                                 f'(parameters: {", ".join(model.params)})')
            estimate = None if args.estimate is None else args.estimate.split(',')
            if estimate is None and start and set(start) == set(model.params):
                # The model file's starting point (e.g. a published fit), clipped
                # into any --box the user narrowed.
                from .rational import parse_rational
                estimate = []
                for name in model.params:
                    lo, hi = (parse_rational(e) for e in bounds[name])
                    estimate.append(str(min(max(parse_rational(start[name]), lo), hi)))
            measurements, noise = read_ode_data(args.data, with_noise=True)
            if noise is not None and args.eps is not None:
                print('note: --eps is ignored; the CSV\'s "noise" column sets every bound')
            if noise is None and args.eps is None:
                raise ValueError('give --eps (the noise bound), or a "noise" column in the CSV')
            if noise is not None:
                args.eps = str(max(noise))   # unused by the proof: each row has its own bound
            if args.target == 'all':
                return run_all_targets(model, measurements, noise, bounds, estimate, args)
            result = identify_ode(
                model, measurements, args.eps,
                [bounds[name] for name in model.params], args.target,
                estimate=estimate, output=args.output, starts=args.starts, noise=noise,
                max_iter=args.max_iter, seed=args.seed, fit_options={'depth': args.depth})
        except (ValueError, RuntimeError, OSError, ImportError) as error:
            print(f'ODE workflow failed (nothing proved): {describe_error(error)}')
            return 2
        print(explain_ode(result, model.params, args.target, args.eps, args.output,
                          per_row=noise is not None))
        return (0 if result.report.verdict is Verdict.VALID else
                1 if result.report.verdict is Verdict.INVALID else 2)
    if args.command == 'report':
        if args.depth < 0:
            parser.error('--depth must be nonnegative')
        from .report import write_report
        try:
            result = write_report(args.certificate, args.output, depth=args.depth)
        except (OSError, ValueError, ImportError) as error:
            print(f'Report failed: {describe_error(error)}')
            return 1
        print(f'{result.verdict.value}: wrote {args.output}/report.md')
        return (0 if result.verdict is Verdict.VALID else
                1 if result.verdict is Verdict.INVALID else 2)

    if args.command == "check":
        if args.depth < 0:
            parser.error("--depth must be nonnegative")
        if args.workers is not None and args.workers < 1:
            parser.error("--workers must be positive")
        import hashlib

        from .parallel import check_parallel
        rows = []
        for path in args.files:
            digest = None
            try:
                cert = read_certificate_file(
                    path, args.max_megabytes and args.max_megabytes * 1024 * 1024)
                report = check_parallel(cert, args.depth, args.workers)
                if isinstance(cert, dict) and isinstance(cert.get('problem'), dict):
                    # What the claim is about (model, data, bounds, box, target):
                    # compare this with the problem you meant to check.
                    about = cert['problem']
                    claim = cert.get('claim')
                    if isinstance(claim, dict) and 'target_expr' in claim:
                        # a derived-quantity claim is about this expression too
                        about = {'problem': about, 'target_expr': claim['target_expr']}
                    canon = json.dumps(about, sort_keys=True, separators=(',', ':'),
                                       ensure_ascii=True)
                    digest = hashlib.sha256(canon.encode()).hexdigest()
            except (OSError, CertificateError) as exc:
                report = Report(Verdict.INVALID, (str(exc),))
            rows.append({"file": path, **report.to_dict(), "problem_sha256": digest})
        if args.json:
            print(json.dumps(rows, indent=2))
        else:
            for row in rows:
                print(f"{row['file']}: {row['verdict']}: {'; '.join(row['reasons'])}")
                if row['problem_sha256']:
                    print(f"  about: problem sha256 {row['problem_sha256']} (the model, data, "
                          "bounds, box and target stored in the certificate; the verdict is "
                          "about that problem, so check it is the one you meant)")
        verdicts = {row['verdict'] for row in rows}
        return 1 if "INVALID" in verdicts else 2 if "INCONCLUSIVE" in verdicts else 0
    if args.command == "example":
        name = args.name.removesuffix(".json")
        directory = files("twindex").joinpath("data")
        names = {p.name for p in directory.iterdir() if p.name.endswith(".json")}
        if f"{name}.json" not in names:
            parser.error(f"unknown example {name!r}; choose from {', '.join(sorted(names))}")
        print(directory.joinpath(f"{name}.json").read_text(encoding="utf-8"), end="")
        return 0
    try:
        if args.command == "audit-model":
            from importlib import import_module
            from pathlib import Path

            from .general import audit_model

            module, separator, name = args.forward.partition(":")
            if not separator or not module or not name:
                raise ValueError("forward must be module:function")
            forward = getattr(import_module(module), name, None)
            if not callable(forward):
                raise ValueError("module:function must name a callable")
            data = json.loads(Path(args.data).read_text(encoding="utf-8"))
            eps = [float(v) for v in args.epsilon.split(",")]
            prior = [[float(v) for v in item.split(",")] for item in args.prior]
            estimate = None if args.estimate is None else [
                float(v) for v in args.estimate.split(",")]
            report = audit_model(forward, data, prior, eps[0] if len(eps) == 1 else eps,
                                 estimate=estimate, starts=args.starts, seed=args.seed,
                                 max_iter=args.max_iter)
            Path(args.output).write_text(json.dumps(report.to_dict(), indent=2, allow_nan=False)
                                         + "\n", encoding="utf-8")
            print(f"wrote numerical evidence (not a proof) to {args.output}")
            return 0 if report.search["feasible_samples"] else 2

        # Replay and examples work without the optional numpy dependency.

        from .search import find_pair, make_problem, sivia

        if args.command == "audit":
            from .audit import audit, read_data
            from .model import Model, Problem
            from .poly import Poly
            from .rational import parse_rational

            if args.depth < 0 or args.rounds < 1 or args.n < 2:
                raise ValueError("require depth >= 0, rounds >= 1 and n >= 2")
            terms = []
            for item in args.power or ["3:1"]:
                power, coefficient = item.split(":")
                terms.append((int(power), parse_rational(coefficient)))
            model = Model(args.degree, Poly(args.source.split(",")), tuple(terms))
            prior = [tuple(item.split(",")) for item in args.prior]
            if len(prior) == 1:
                prior *= model.num_params
            sensors, data = read_data(args.data)
            problem = Problem.build(sensors, data, args.epsilon, prior, args.target, model)
            estimate = None if args.estimate is None else tuple(
                parse_rational(v) for v in args.estimate.split(","))
            if estimate is not None and len(estimate) != model.num_params:
                raise ValueError("estimate length must match model.num_params")
            code, summary = audit(problem, args.output, estimate=estimate, n=args.n,
                                  rounds=args.rounds, depth=args.depth)
            print(summary)
            return code

        if args.command == "sivia":
            problem = load_certificate(args.problem).problem
            cert = sivia(problem, args.max_leaves, args.min_width, n=args.n, depth=args.depth,
                         mode=args.mode)
            dump_certificate(cert, args.output)
            print(f"wrote VALID paving to {args.output}; bounds = {cert['claim']}")
            return 0

        problem = make_problem(
            [500] * 4, [Fraction(i, 6) for i in range(1, 6)],
            args.epsilon, [[0, 1000]] * 4, n=args.n,
        )
        cert = find_pair(problem, n=args.n, rounds=args.rounds)
        dump_certificate(cert, args.output)
    except (ValueError, RuntimeError, OSError, ImportError) as exc:
        parser.error(str(exc))
    print(f"wrote VALID pair to {args.output}; gap = {cert['claim']['gap']}")
    return 0



TEMPLATE_TITLES = {
    'enzyme': 'enzyme kinetics with an explicit complex (mass action)',
    'flu': 'SIR epidemic, real data: school influenza 1978, 13 days',
    'flu_bed': 'the same outbreak with a stage confined to bed',
    'hill_repression': 'gene repression with a Hill function',
    'michaelis_menten': 'Michaelis-Menten substrate depletion (Vmax/Km ridge)',
    'pk2': 'two-compartment pharmacokinetics',
    'predator_prey_holling': 'Rosenzweig-MacArthur predator-prey, prey observed',
    'seasonal_sir': 'SIR epidemic with seasonal forcing',
    'sir': 'SIR epidemic, early prevalence, target R0',
}


def run_template(name, output):
    """List the bundled ODE templates, or write one and print the command to run."""
    root = files('twindex').joinpath('data', 'templates')
    names = sorted(entry.name for entry in root.iterdir() if entry.is_dir())
    if name is None:
        print('ODE templates (twindex template NAME writes one):')
        for n in names:
            print(f'  {n:<22} {TEMPLATE_TITLES.get(n, "")}')
        return 0
    if name not in names:
        print(f'unknown template {name!r}; choose one of: {", ".join(names)}')
        return 1
    folder = output or name
    os.makedirs(folder, exist_ok=True)
    source = root.joinpath(name)
    md = json.loads(source.joinpath('manifest.json').read_text())
    model = json.loads(source.joinpath('model.json').read_text())
    params = model['params']
    model['prior'] = {p: list(ab) for p, ab in zip(params, md['box'], strict=True)}
    with open(os.path.join(folder, 'model.json'), 'w') as handle:
        handle.write(json.dumps(model, indent=2) + '\n')
    with open(os.path.join(folder, 'data.csv'), 'w') as handle:
        handle.write(source.joinpath('data.csv').read_text())
    model_path, data_path = os.path.join(folder, 'model.json'), os.path.join(folder, 'data.csv')
    print(f"Wrote {model_path} and {data_path}: {TEMPLATE_TITLES.get(name, name)}.")
    nominal = ', '.join(f'{p}={v}' for p, v in zip(params, md['nominal'], strict=True))
    if 'data_source' in md:
        print(f"Data are real: {md['data_source']}.")
    else:
        print(f"Data are synthetic: the model integrated at {nominal}, "
              f"observing {md['observable']} at t = {', '.join(md['measurement_times'])} "
              f"({md.get('time_unit', 'time units')}).")
    print(f"Assumptions: {md['assumptions']}")
    print('Prior ranges (the "prior" in model.json; override with --box NAME=LO,HI): '
          + ', '.join(f'{p} in [{lo}, {hi}]' for p, (lo, hi) in zip(params, md['box'],
                                                                   strict=True)))
    print('Next, run:')
    if 'data_source' in md:
        print(f"  twindex best-fit {model_path} {data_path} --output {os.path.join(folder, 'out')}")
        return 0
    print(f"  twindex ode {model_path} {data_path} --eps {md['epsilon']} "
          f"--target {md['target']} --output {os.path.join(folder, 'out')}")
    return 0


def describe_error(error):
    """Turn common environment errors into the action that fixes them."""
    if isinstance(error, ImportError):
        missing = getattr(error, 'name', None) or str(error)
        for package in ('numpy', 'scipy', 'matplotlib'):
            if package in missing:
                return (f'this command needs {package}, which is not installed. '
                        "Install the ODE extras with: pip install 'twindex[ode]'")
        for package, extra in (('yaml', 'petab'), ('libsbml', 'sbml')):
            if package in missing:
                return (f'this command needs {package}, which is not installed. '
                        f"Install it with: pip install 'twindex[{extra}]'")
        return str(error)
    if isinstance(error, FileNotFoundError):
        return f'file not found: {error.filename}'
    if isinstance(error, IsADirectoryError):
        return f'expected a file but got a folder: {error.filename}'
    return str(error)


def run_import_petab(args):
    from .petab import petab_to_problem
    try:
        model, rows, notes = petab_to_problem(args.problem, condition=args.condition,
                                              eps=args.eps, sigmas=args.sigmas,
                                              fix=args.fix.split(',') if args.fix else ())
        os.makedirs(args.output, exist_ok=True)
        model_path = os.path.join(args.output, 'model.json')
        data_path = os.path.join(args.output, 'data.csv')
        with open(model_path, 'w') as handle:
            handle.write(json.dumps(model, indent=2) + '\n')
        with open(data_path, 'w') as handle:
            handle.write('t,observable,y,noise\n')
            handle.writelines(f'{t},{name},{y},{bound}\n' for t, name, y, bound in rows)
    except (ValueError, OSError, ImportError, KeyError) as error:
        print(f'PEtab import failed: {describe_error(error)}')
        return 2
    print(f"Wrote {model_path} ({len(model['states'])} states, parameters "
          f"{', '.join(model['params']) or 'none'}) and {data_path} ({len(rows)} rows).")
    for note in notes:
        print(f'  {note}')
    target = model['params'][0] if model['params'] else 'PARAM'
    print('Next: twindex ode ' + ' '.join(shlex_quote(x) for x in (model_path, data_path))
          + f' --target {target}   (or --target all)')
    return 0


def shlex_quote(text):
    import shlex
    return text if os.name == 'nt' else shlex.quote(text)


def read_inputs(args, path=None, box=None):
    """The model, the range of every parameter (--box over the file's prior) and its start."""
    from .identify import read_ode_model
    model, prior, start = read_ode_model(path or args.model, with_prior=True,
                                         with_estimate=True)
    bounds = {}
    for item in args.box if box is None else box:
        name, sep, endpoints = item.partition('=')
        name, endpoints = name.strip(), endpoints.strip()
        if endpoints[:1] in '[(' and endpoints[-1:] in '])' and endpoints:
            endpoints = endpoints[1:-1]  # accept R0=[1,3] as well as R0=1,3
        pair = [e.strip() for e in endpoints.split(',')]
        if not sep or len(pair) != 2:
            raise ValueError(f'--box {item!r} must look like NAME=LO,HI')
        if name not in model.params:
            raise ValueError(f'--box names {name!r}, which is not a model parameter '
                             f'(parameters: {", ".join(model.params)})')
        if name in bounds:
            raise ValueError(f'--box gives {name!r} twice')
        bounds[name] = tuple(pair)
    bounds = {**prior, **bounds}  # --box overrides the model file's prior
    missing = [name for name in model.params if name not in bounds]
    if missing:
        raise ValueError('--box is missing for ' + ', '.join(missing) +
                         ' (give one --box NAME=LO,HI per parameter, or a "prior" '
                         'in the model file)')
    return model, bounds, start


def _exact(v):
    """A fraction whose denominator divides a power of ten, written out in full."""
    text = format(Decimal(v.numerator) / Decimal(v.denominator), 'f')
    return text.rstrip('0').rstrip('.') if '.' in text else text


def run_best_fit(args):
    """`twindex best-fit`: prove how well a model can fit its data at best."""
    from .certificate_files import write_certificate_file
    results = []
    try:
        from .identify import read_ode_data
        from .ode import ODEProblem
        from .search_limit import best_fit
        measurements, noise = read_ode_data(args.data, with_noise=True)
        if noise is not None and args.eps is not None:
            print('note: --eps is ignored; the CSV\'s "noise" column sets every bound')
        plain = noise is None and args.eps is None
        unit = '' if plain else ' times the noise bound'
        for path in [args.model, *([args.versus] if args.versus else [])]:
            model, bounds, _ = read_inputs(args, path, args.box if path == args.model else [])
            problem = ODEProblem(model, measurements, args.eps or (max(noise) if noise else 1),
                                 [bounds[name] for name in model.params], 0, noise)
            folder = args.output if path == args.model else os.path.join(args.output, 'versus')
            if args.versus:
                print(f'{path}:')
            result = best_fit(problem, digits=args.digits, max_seconds=args.max_seconds,
                              workers=args.workers or os.cpu_count() or 1, seed=args.seed,
                              progress=None if args.quiet else lambda text: print(
                                  '  ' + text, flush=True))
            os.makedirs(folder, exist_ok=True)
            saved, size = [], 0
            for name, cert in (('no-better-fit', result.refutation), ('best-fit', result.witness)):
                if cert is not None:
                    saved.append(os.path.join(folder, name + '.json.gz'))
                    size = max(size, write_certificate_file(cert, saved[-1]))
            describe_best_fit(result, model, unit, plain, saved, size)
            results.append(result)
    except (ValueError, RuntimeError, OSError, ImportError) as error:
        print(f'Best-fit search failed (nothing proved): {describe_error(error)}')
        return 2
    if args.versus:
        one, two = results
        for a, b, x, y in ((one, two, args.model, args.versus),
                           (two, one, args.versus, args.model)):
            if a.upper is not None and b.lower is not None and a.upper < b.lower:
                print(f'PROVED: {x} fits these data better than {y} can with any parameters '
                      f'in its box (worst misfit at most {_exact(a.upper)} against more than '
                      f'{_exact(b.lower)}{unit}).')
                break
        else:
            print('Neither model is proved to fit better. More --digits may decide.')
    return 0 if all(r.lower is not None and r.upper is not None for r in results) else 2


def run_range(args):
    """`twindex range`: prove between which values a parameter must lie."""
    try:
        from .identify import read_ode_data
        from .simple import Model
        measurements, noise = read_ode_data(args.data, with_noise=True)
        if noise is None and args.eps is None:
            raise ValueError('give the noise bound with --eps or a "noise" column in the CSV')
        if noise is not None and args.eps is not None:
            print('note: --eps is ignored; the CSV\'s "noise" column sets every bound')
        ode, bounds, _ = read_inputs(args, args.model, args.box)
        model = Model.__new__(Model)
        model.ode, model.ranges = ode, {name: tuple(map(Fraction, bounds[name]))
                                        for name in ode.params}
        result = model.range_of(measurements, noise or args.eps, args.target,
                                digits=args.digits, max_seconds=args.max_seconds,
                                workers=args.workers or os.cpu_count() or 1,
                                progress=None if args.quiet else lambda text: print(
                                    '  ' + text, flush=True))
        print(result)
        saved = result.save(args.output)
    except (ValueError, RuntimeError, OSError, ImportError) as error:
        print(f'Range search failed (nothing proved): {describe_error(error)}')
        return 2
    if saved:
        size = max(len(gzip.decompress(path.read_bytes())) for path in saved)
        large = f'--max-megabytes {size // 2 ** 20 + 1} ' if size > MAX_CERTIFICATE_BYTES else ''
        print(f'({result.boxes} boxes)\nRe-check the proofs anywhere: twindex check {large}'
              + ' '.join(shlex_quote(str(path)) for path in saved))
    done = result.empty or all(c or r for c, r in zip(result.cut, result.reaches, strict=True))
    return 0 if done and saved else 2


def describe_best_fit(result, model, unit, plain, saved, size):
    """Print what was proved. The limits are written exactly, never rounded."""
    low, high = result.lower, result.upper
    if low is not None and low > 0:
        print(f'PROVED: whatever the parameters in the box, the model misses some measurement by '
              f'more than {_exact(low)}{unit}.')
    if high is not None:
        print(f'PROVED: some parameters keep every measurement within {_exact(high)}{unit}: '
              + ', '.join(f'{n} = {float(v):.6g}' for n, v in
                          zip(model.params, result.theta, strict=True))
              + ' (rounded; exact in the file).')
    if not plain and high is not None and high <= 1:
        print('So the model CAN fit the data within the noise bounds.')
    elif not plain and low is not None and low >= 1:
        print('So NO parameters in the box fit the data within the noise bounds.')
    if low is None:
        print(f'No lower limit was proved in {result.seconds:.0f} s. Try fewer --digits, a smaller '
              '--box or more --max-seconds. The numerical best fit is '
              f'{result.numerical:.6g}{unit}.')
    elif result.boxes:
        print(f'({result.boxes} boxes, {result.seconds:.0f} s)')
    if saved:
        large = f'--max-megabytes {size // 2 ** 20 + 1} ' if size > MAX_CERTIFICATE_BYTES else ''
        print(f'Re-check the proofs anywhere: twindex check {large}'
              + ' '.join(map(shlex_quote, saved)))


def run_all_targets(model, measurements, noise, bounds, estimate, args):
    """Run the ODE workflow once per parameter and print one verdict line each."""
    from .identify import identify_ode
    words = {'certified_pair': 'NOT PINNED DOWN (proved)',
             'witness_only': 'no twin found (not a proof of identifiability)',
             'incompatible': 'no fit found', 'inconclusive': 'inconclusive'}
    print(f'Checking each of {len(model.params)} parameters; one search per parameter.')
    width = max(len(p) for p in model.params)
    codes = []
    for name in model.params:
        result = identify_ode(
            model, measurements, args.eps, [bounds[p] for p in model.params], name,
            estimate=estimate, output=os.path.join(args.output, name), starts=args.starts,
            noise=noise, max_iter=args.max_iter, seed=args.seed,
            fit_options={'depth': args.depth})
        line = f'  {name:<{width}}  {words.get(result.status, result.status)}'
        if result.lower is not None:
            low, high = (th[model.params.index(name)] for th in (
                w['theta'] for w in result.certificate['witnesses']))
            line += f': {_short(low)} and {_short(high)} both fit (gap {_short(result.lower)})'
        print(line)
        codes.append(0 if result.report.verdict is Verdict.VALID else
                     1 if result.report.verdict is Verdict.INVALID else 2)
    print('A proved twin is a lower bound on that parameter\'s uncertainty. "No twin '
          'found" proves nothing: the search may have missed one.')
    print(f'Per-parameter certificates and reports: {args.output}/<parameter>/')
    return max(codes)


def _short(value):
    return f'{float(Fraction(value)):.4g}'


def misfit_hint(result, eps, per_row=False):
    """Say how far the best numerical fit is from the noise bound, if it is outside it."""
    audit = getattr(result, 'numerical_audit', None)
    misfit = None if audit is None else audit.local.get('max_scaled_misfit')
    if misfit is None or misfit <= 1:
        return ''
    if per_row:
        return (f'  The best numerical fit found misses some measurement by {misfit:.3g} times '
                f'its noise bound. If that is plausible, scale the noise column by about '
                f'{misfit * 1.1:.2g} (a hint, not a proof that smaller bounds fail).')
    suggested = float(Fraction(eps)) * misfit * 1.1
    return (f'  The best numerical fit found misses some measurement by {misfit:.3g} times '
            f'the noise bound. If that noise level is plausible, retry with '
            f'--eps {suggested:.2g} (this is a hint, not a proof that smaller eps fails).')


def explain_ode(result, params, target, eps, output, per_row=False):
    """Plain-language summary of an ODE identification run (for people, not parsing)."""
    verdict = result.report.verdict.value
    cert = result.certificate or {}
    thetas = [w['theta'] for w in cert.get('witnesses', [])]
    files = (f"Files: {os.path.join(output, 'report.md')} (read this), "
             f"{os.path.join(output, 'certificate.json')}\n"
             f"Re-check the proof anywhere: twindex check "
             f"{os.path.join(output, 'certificate.json')}")
    def row(theta):
        return '    ' + ', '.join(f'{n} = {_short(v)}' for n, v in zip(params, theta, strict=True))
    if result.status == 'certified_pair':
        lines = [f'{verdict}: proved that these data cannot pin down {target}.',
                 '  These two parameter sets both fit every measurement within '
                 + ("its own noise bound (CSV 'noise' column):" if per_row else f'+-{eps}:'),
                 row(thetas[0]), row(thetas[1]),
                 f'  So any method that estimates {target} from these data can be off by at '
                 f'least {_short(result.lower) } / 2 = {_short(result.lower / 2)} '
                 f'in the worst case (exact gap {result.lower}).',
                 '  This is a lower bound on the uncertainty; it does not say how large '
                 'the uncertainty could be.']
    elif result.status == 'witness_only':
        lines = [f'{verdict}: one parameter set provably fits the data, but no twin was found.',
                 row(thetas[0]) if thetas else '',
                 f'  This does NOT prove {target} is determined: the search may have missed a '
                 'twin. Try more --starts, a wider --box, or `twindex ode-sivia` on the '
                 'certificate for a certified upper bound.']
    elif result.status == 'incompatible':
        lines = [f'{verdict}: no fit found. The attempted parameter set provably does not '
                 'fit the data.',
                 '  This rules out that one point only, not the whole prior. Check --eps '
                 '(too small?), units, and the --estimate.', misfit_hint(result, eps, per_row)]
    else:
        reason = result.report.reasons[0] if result.report.reasons else 'no reason given'
        lines = [f'{verdict}: nothing was proved either way ({reason}).',
                 '  Common fixes: a larger --eps if the noise bound is unrealistically tight, '
                 'a narrower --box, more --starts, or a shorter time horizon.',
                 misfit_hint(result, eps, per_row)]
    return '\n'.join([line for line in lines if line] + [files])


if __name__ == "__main__":
    raise SystemExit(main())
