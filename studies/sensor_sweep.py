"""Reproducible v1 sensor/noise experiment; all bounds are replayed exactly.

Run from the repository root with PYTHONPATH=. python studies/sensor_sweep.py.
Matplotlib is needed only with --plot. Timings are measurements, not certificates.
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from twindex.certificate import dump_certificate
from twindex.checker import Verdict, check_certificate
from twindex.search import find_pair, make_problem, sivia

SENSORS = (3, 5, 9, 17)
NOISE = ("1/100", "1/1000", "1/10000", "1/100000")


def run_case(count, epsilon, output, *, max_leaves=16, n=24, depth=4, target=0):
    """Write a pair and full-prior paving, recording certified bounds and costs."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    problem = make_problem([500] * 4, [Fraction(i, count + 1) for i in range(1, count + 1)],
                           epsilon, [[0, 1000]] * 4, n=n, target=target)
    pair = find_pair(problem, n=n, rounds=2, depth=depth)
    pair_seconds = perf_counter() - start
    start = perf_counter()
    paving = sivia(problem, max_leaves=max_leaves, n=n, depth=depth, affine=False)
    paving_seconds = perf_counter() - start
    reports = [check_certificate(c, depth) for c in (pair, paving)]
    if any(r.verdict is not Verdict.VALID for r in reports):
        raise RuntimeError("study certificate failed exact replay")
    stem = f"m{count}_eps{Fraction(epsilon).denominator}"
    if target:
        stem = f"target{target}_" + stem
    pair_path, paving_path = f"{stem}_pair.json", f"{stem}_paving.json"
    dump_certificate(pair, output / pair_path)
    dump_certificate(paving, output / paving_path)
    leaves = reports[1].details["leaves"]
    return dict(target=target, sensors=count, epsilon=epsilon, lower=pair["claim"]["gap"],
                upper=paving["claim"]["upper"], max_leaves=max_leaves, n=n, depth=depth,
                inside=leaves["inside"], outside=leaves["outside"],
                unresolved=leaves["unresolved"], pair_seconds=f"{pair_seconds:.6f}",
                paving_seconds=f"{paving_seconds:.6f}", pair=pair_path, paving=paving_path)


def plot(rows, output):
    """Plot proven lower/upper bounds; no interpolated identifiability threshold."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 5))
    for count in SENSORS:
        group = [r for r in rows if r["sensors"] == count]
        xs = [float(Fraction(r["epsilon"])) for r in group]
        line, = ax.plot(xs, [float(Fraction(r["lower"])) for r in group],
                        "o-", label=f"{count} sensors: lower")
        ax.plot(xs, [float(Fraction(r["upper"])) for r in group], "--",
                color=line.get_color(), alpha=0.6)
    ax.set(xscale="log", xlabel="Sensor noise bound epsilon",
           ylabel="Certified bounds on target diameter", ylim=(0, 1050),
           title="Solid: pair lower bounds; dashed: full-prior paving upper bounds")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output, dpi=160)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("studies/results"))
    parser.add_argument("--max-leaves", type=int, default=16)
    parser.add_argument("--plot", action="store_true")
    parser.add_argument("--target", type=int, default=0, choices=range(4))
    args = parser.parse_args(argv)
    rows = []
    for count in SENSORS:
        for epsilon in NOISE:
            row = run_case(count, epsilon, args.output, max_leaves=args.max_leaves,
                           target=args.target)
            rows.append(row)
            print(f"M={count}, epsilon={epsilon}: {row['lower']} <= D <= {row['upper']}",
                  flush=True)
    with (args.output / "summary.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if args.plot:
        plot(rows, args.output / "sensor_sweep.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
