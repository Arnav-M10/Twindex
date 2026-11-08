"""Command line replay and untrusted certificate generation."""
import argparse
import json
from importlib.resources import files

from .certificate import (
    CertificateError,
    dump_certificate,
    load_certificate,
    read_certificate_json,
)
from .checker import Report, Verdict, check_certificate


def main(argv=None):
    parser = argparse.ArgumentParser(prog="twindex")
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("check", help="replay certificates using exact arithmetic")
    check.add_argument("files", nargs="+")
    check.add_argument("--depth", type=int, default=6)
    check.add_argument("--json", action="store_true")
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
    general = commands.add_parser("audit-model", help="numerical audit of a Python forward map")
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
    args = parser.parse_args(argv)
    if args.command == 'report':
        if args.depth < 0:
            parser.error('--depth must be nonnegative')
        from .report import write_report
        try:
            result = write_report(args.certificate, args.output, depth=args.depth)
        except (OSError, ValueError, ImportError) as error:
            print(f'Report failed: {error}')
            return 1
        print(f'{result.verdict.value}: wrote {args.output}/report.md')
        return (0 if result.verdict is Verdict.VALID else
                1 if result.verdict is Verdict.INVALID else 2)

    if args.command == "check":
        if args.depth < 0:
            parser.error("--depth must be nonnegative")
        rows = []
        for path in args.files:
            try:
                report = check_certificate(read_certificate_json(path), args.depth)
            except (OSError, CertificateError) as exc:
                report = Report(Verdict.INVALID, (str(exc),))
            rows.append({"file": path, **report.to_dict()})
        if args.json:
            print(json.dumps(rows, indent=2))
        else:
            for row in rows:
                print(f"{row['file']}: {row['verdict']}: {'; '.join(row['reasons'])}")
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
        from fractions import Fraction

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


if __name__ == "__main__":
    raise SystemExit(main())
