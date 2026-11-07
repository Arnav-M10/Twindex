"""Command line replay and untrusted certificate generation."""
import argparse
import json
from importlib.resources import files

from .certificate import CertificateError, dump_certificate, load_certificate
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
    args = parser.parse_args(argv)
    if args.command == "check":
        if args.depth < 0:
            parser.error("--depth must be nonnegative")
        rows = []
        for path in args.files:
            try:
                report = check_certificate(load_certificate(path), args.depth)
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
        # Replay and examples work without the optional numpy dependency.
        from fractions import Fraction

        from .search import find_pair, make_problem, sivia

        if args.command == "sivia":
            problem = load_certificate(args.problem).problem
            cert = sivia(problem, args.max_leaves, args.min_width, n=args.n, depth=args.depth)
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
