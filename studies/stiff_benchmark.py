"""Stiff-system benchmark for ODE witness certification (untrusted search, exact replay).

Three families with a stiffness knob, each certified at its true parameter:

* ``layer``: x' = -lam (x - y), y' = -y, x(0) = 0, y(0) = 1. A boundary layer of
  width 1/lam; the max-norm log-norm is <= 0 for every lam, so only resolution
  of the fast transient is at stake.
* ``robertson``: scaled Robertson kinetics, y1' = -k1 y1 + k3 y2 y3,
  y2' = k1 y1 - k3 y2 y3 - k2 y2^2, y3' = k2 y2^2. k1 = 1/25 fixed, (k2, k3)
  grows toward the classical (3e7, 1e4).
* ``vdp``: Van der Pol, x' = y, y' = mu (1 - x^2) y - x, on horizons T = 4, 12
  and 24 (data at T/4, T/2, 3T/4, T). For mu = 20 the longest window contains a
  relaxation jump (near t = 16). Nonlinear; its max-norm log-norm is at least
  1 everywhere, so error bounds grow like exp(T): a horizon test as much as a
  stiffness test.

Data are the floating-point solution at fixed times, rounded to 12 significant
digits, with epsilon = 1e-3. The witness search (``fit_witness_ode``, default
budget: 8 -> 128 uniform segments, degree 14 -> 26, tube 1e-8 .. 1e-2, then a
checker-guided graded mesh of up to 512 segments) runs in a
subprocess with a wall-clock limit; the result is then replayed by the exact
checker. A VALID witness at the true parameter is what any twin or upper-bound
certificate needs first, so failure here bounds what Twindex can certify.

    PYTHONPATH=. python studies/stiff_benchmark.py --timeout 300
"""

import argparse
import json
import multiprocessing as mp
import platform
import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "studies" / "results" / "stiff"

CASES = (
    [("layer", f"lam={lam}", {"lam": str(lam)}, None)
     for lam in (1, 10, 100, 1000, 10000, 100000)]
    + [("robertson", f"k2={k2},k3={k3}", {"k1": "1/25", "k2": str(k2), "k3": str(k3)}, None)
       for k2, k3 in ((30, 1), (3000, 10), (300000, 100), (30000000, 10000))]
    + [("vdp", f"mu={mu},T={T}", {"mu": str(mu)}, [str(T * j // 4) for j in (1, 2, 3, 4)])
       for mu in (1, 5, 20) for T in (4, 12, 24)]
)

MODELS = {
    "layer": dict(states=["x", "y"], params=["lam"], rhs=["-lam*(x - y)", "-y"],
                  initial=["0", "1"], observables={"x": "x"},
                  times=["1/4", "1/2", "1", "2"]),
    "robertson": dict(states=["y1", "y2", "y3"], params=["k1", "k2", "k3"],
                      rhs=["-k1*y1 + k3*y2*y3", "k1*y1 - k3*y2*y3 - k2*y2**2", "k2*y2**2"],
                      initial=["1", "0", "0"], observables={"y1": "y1", "y3": "y3"},
                      times=["1", "2", "3", "4"]),
    "vdp": dict(states=["x", "y"], params=["mu"], rhs=["y", "mu*(1 - x**2)*y - x"],
                initial=["2", "0"], observables={"x": "x"}, times=None),
}


def run_case(family, values, times, queue):
    from fractions import Fraction

    from twindex.checker import check_certificate
    from twindex.ode import ODEModel, ODEProblem, make_certificate_ode
    from twindex.solver_ode import fit_witness_ode, simulate

    spec = MODELS[family]
    model = ODEModel(spec["states"], spec["params"], spec["rhs"], spec["initial"],
                     spec["observables"])
    theta = tuple(Fraction(values[p]) for p in spec["params"])
    times = [Fraction(t) for t in (times or spec["times"])]
    dense = simulate(model, theta, max(times))
    index = {s: i for i, s in enumerate(spec["states"])}
    rows = []
    for t in times:
        u = dense(float(t))
        for name in spec["observables"]:
            rows.append((t, name, Fraction(f"{float(u[index[name]]):.12g}")))
    problem = ODEProblem(model, tuple(rows), Fraction(1, 1000),
                         tuple((v / 2, v * 2) for v in theta))
    started = perf_counter()
    cand, report = fit_witness_ode(problem, theta)
    search = perf_counter() - started
    cert = make_certificate_ode(problem, [(theta, cand)])
    started = perf_counter()
    replay = check_certificate(json.loads(json.dumps(cert)))
    queue.put(dict(verdict=replay.verdict.value, search_verdict=report.verdict.value,
                   segments=len(cand.breaks) - 1, degree=max(len(q.coeffs) - 1
                                                             for p in cand.pieces for q in p),
                   delta=str(cand.delta), search_seconds=round(search, 2),
                   replay_seconds=round(perf_counter() - started, 2),
                   certificate_bytes=len(json.dumps(cert)),
                   reason=(replay.reasons or [""])[0][:120]))


def robertson_lognorm():
    """Weighted max-norm log-norm along each Robertson solution (float diagnostic).

    Uses the same magnitude weights as ``scales='auto'``. Theorem 11's bound
    grows like exp(integral of mu), so a large integral rules out certification
    on [0, 4] with diagonal weights, whatever the mesh.
    """
    import numpy as np
    from scipy.integrate import solve_ivp

    for family, label, values, _ in CASES:
        if family != "robertson":
            continue
        k1, k2, k3 = (float(Fraction(values[k])) for k in ("k1", "k2", "k3"))

        def f(t, y, k1=k1, k2=k2, k3=k3):
            return [-k1 * y[0] + k3 * y[1] * y[2],
                    k1 * y[0] - k3 * y[1] * y[2] - k2 * y[1] ** 2, k2 * y[1] ** 2]

        sol = solve_ivp(f, (0, 4), [1, 0, 0], method="Radau", rtol=1e-10, atol=1e-14,
                        dense_output=True)
        ts = np.linspace(1e-3, 4, 400)
        ys = sol.sol(ts)
        w = np.maximum(np.abs(ys).max(axis=1), 1e-3 * np.abs(ys).max())
        mus = []
        for y in ys.T:
            jac = np.array([[-k1, k3 * y[2], k3 * y[1]],
                            [k1, -k3 * y[2] - 2 * k2 * y[1], -k3 * y[1]],
                            [0, 2 * k2 * y[1], 0]]) * w[None, :] / w[:, None]
            mus.append(max(jac[i, i] + sum(abs(jac[i, j]) for j in range(3) if j != i)
                           for i in range(3)))
        print(f"{label}: mu in [{min(mus):.3g}, {max(mus):.3g}], "
              f"integral over [0, 4] ~ {np.trapezoid(mus, ts):.3g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=float, default=300)
    ap.add_argument("--only", default=None, help="family name to run")
    ap.add_argument("--lognorm", action="store_true",
                    help="print the Robertson log-norm diagnostic and exit")
    args = ap.parse_args()
    if args.lognorm:
        robertson_lognorm()
        return
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for family, label, values, times in CASES:
        if args.only and family != args.only:
            continue
        queue = mp.Queue()
        proc = mp.Process(target=run_case, args=(family, values, times, queue))
        started = perf_counter()
        proc.start()
        proc.join(args.timeout)
        if proc.is_alive():
            proc.kill()
            proc.join()
            row = dict(verdict="TIMEOUT")
        elif proc.exitcode:
            row = dict(verdict="ERROR", exitcode=proc.exitcode)
        else:
            row = queue.get()
        row.update(family=family, case=label, wall_seconds=round(perf_counter() - started, 1))
        results.append(row)
        print(json.dumps(row), flush=True)
        payload = dict(python=sys.version.split()[0], machine=platform.machine(),
                       processor=platform.processor(), timeout=args.timeout, results=results)
        (OUT / "stiff.json").write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
