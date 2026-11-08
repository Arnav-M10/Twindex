"""Monotone contractor paving (untrusted generator; every claim checked exactly).

THEORY Theorem 6: with g >= 0 and nonnegative boundary values, u_theta(x) is
nonincreasing in every theta_j. On a box [lo, hi]:

* the slab theta_j >= t is outside C_y if, at some sensor, u at the corner
  (lo with theta_j = t) is already below y_i - eps (it is the LARGEST u in the slab);
* the slab theta_j <= t is outside C_y if, at some sensor, u at the corner
  (hi with theta_j = t) is already above y_i + eps (the SMALLEST u in the slab).

So instead of bisecting at midpoints we split exactly where the data stop being
reachable, found by a 1-D numerical root-find, and certify the cut-off slab as an
'outside' leaf with the exact two-corner check. The output is an ordinary paving
certificate (bisection tree with arbitrary split points), so nothing new enters
the trusted core; the final certificate is replayed exactly.

Usage: python studies/contractor_sivia.py [max_leaves] [problem.json]
"""

import heapq
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval

from twindex.candidate import to_candidate
from twindex.certificate import dump_certificate, load_certificate, make_paving_certificate
from twindex.checker import Verdict, check_box, check_certificate, monotone_hypotheses
from twindex.poly import Poly
from twindex.solver import solve_bvp

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / "studies" / "results" / "phase" / "d3_m17_eps100000_pair.json"
OUT = ROOT / "studies" / "results" / "contractor"


class Engine:
    def __init__(self, problem, depth=4):
        self.problem = problem
        self.model = problem.model
        self.depth = depth
        self.xs = np.array([float(x) for x in problem.sensors])
        self.y = np.array([float(v) for v in problem.data])
        self.eps = float(problem.epsilon)
        self.margin = 1e-3 * self.eps  # numerical safety margin for cut placement
        self.candidates: list[Poly] = []
        self.index: dict[tuple, int] = {}
        self.solves = 0

    # ---- numerics (untrusted) ------------------------------------------------
    def u(self, theta):
        self.solves += 1
        coeffs = solve_bvp([float(t) for t in theta], n=24, model=self.model)
        return chebval(2 * self.xs - 1, coeffs)

    def f_upper(self, lo, j, t):
        """min_i u(lo with theta_j = t)(x_i) - (y_i - eps); decreasing in t."""
        c = list(lo)
        c[j] = t
        return float(np.min(self.u(c) - (self.y - self.eps)))

    def f_lower(self, hi, j, t):
        """max_i u(hi with theta_j = t)(x_i) - (y_i + eps); decreasing in t."""
        c = list(hi)
        c[j] = t
        return float(np.max(self.u(c) - (self.y + self.eps)))

    # ---- exact candidates ---------------------------------------------------
    def cand(self, theta):
        key = tuple(theta)
        if key not in self.index:
            coeffs = solve_bvp([float(t) for t in theta], n=48, model=self.model)
            p = Poly(to_candidate(coeffs, boundary=self.model.boundary))
            self.index[key] = len(self.candidates)
            self.candidates.append(p)
        return self.index[key]

    def certify_outside(self, lo, hi):
        """Exact two-corner check that the box [lo, hi] misses C_y; returns corner indices."""
        i_lo, i_hi = self.cand(lo), self.cand(hi)
        c = [(a + b) / 2 for a, b in zip(lo, hi, strict=True)]
        h = [(b - a) / 2 for a, b in zip(lo, hi, strict=True)]
        rep = check_box(self.problem, c, h, None, "outside", self.depth,
                        corners=(self.candidates[i_lo], self.candidates[i_hi]))
        return (i_lo, i_hi) if rep.verdict is Verdict.VALID else None


def dyadic(t, lo, hi, toward):
    """A short dyadic rational strictly inside (lo, hi), rounded toward `toward`."""
    for bits in range(4, 60):
        scale = 1 << bits
        v = Fraction(int(np.floor(t * scale)) if toward < 0 else int(np.ceil(t * scale)), scale)
        if lo < v < hi:
            return v
    return None


MAX_DEPTH = 190  # stay below the schema limit MAX_PAVING_DEPTH = 200
TARGET_BIAS = 0.25  # 0 disables target-axis bias


def contract(engine, node, lo, hi, leaves, depth):
    """Apply monotone cuts to the box; mutate the tree; return (node, lo, hi, depth)."""
    n = len(lo)
    changed = True
    while changed and depth < MAX_DEPTH:
        changed = False
        for j in range(n):
            if hi[j] - lo[j] <= 0:
                continue
            # upper cut: slab theta_j >= t outside
            if engine.f_upper(lo, j, float(hi[j])) < -engine.margin:
                a, b = float(lo[j]), float(hi[j])
                if engine.f_upper(lo, j, a) < -engine.margin:
                    t_cut = None  # the whole box may be outside; try it below
                else:
                    for _ in range(40):
                        mid = (a + b) / 2
                        if engine.f_upper(lo, j, mid) < -engine.margin:
                            b = mid
                        else:
                            a = mid
                    t_cut = dyadic(b, lo[j], hi[j], +1)
                if t_cut is not None:
                    slab_lo = list(lo)
                    slab_lo[j] = t_cut
                    corners = engine.certify_outside(slab_lo, hi)
                    if corners:
                        keep, out = {}, {"status": "outside", "corners": list(corners)}
                        node.update(split=j, at=t_cut, children=[keep, out])
                        leaves["outside"] += 1
                        node = keep
                        hi = list(hi)
                        hi[j] = t_cut
                        depth += 1
                        changed = True
            # lower cut: slab theta_j <= t outside
            if engine.f_lower(hi, j, float(lo[j])) > engine.margin:
                a, b = float(lo[j]), float(hi[j])
                if engine.f_lower(hi, j, b) > engine.margin:
                    t_cut = None
                else:
                    for _ in range(40):
                        mid = (a + b) / 2
                        if engine.f_lower(hi, j, mid) > engine.margin:
                            a = mid
                        else:
                            b = mid
                    t_cut = dyadic(a, lo[j], hi[j], -1)
                if t_cut is not None:
                    slab_hi = list(hi)
                    slab_hi[j] = t_cut
                    corners = engine.certify_outside(lo, slab_hi)
                    if corners:
                        out, keep = {"status": "outside", "corners": list(corners)}, {}
                        node.update(split=j, at=t_cut, children=[out, keep])
                        leaves["outside"] += 1
                        node = keep
                        lo = list(lo)
                        lo[j] = t_cut
                        depth += 1
                        changed = True
    return node, lo, hi, depth


def run(problem, max_leaves=2000, min_width=Fraction(1, 64)):
    hyp, msg = monotone_hypotheses(problem)
    if hyp is not Verdict.VALID:
        raise SystemExit(f"monotone hypotheses not certified: {msg}")
    engine = Engine(problem)
    k = problem.target
    tree: dict = {}
    leaves = {"outside": 0, "unresolved": 0}
    lo0 = [a for a, _ in problem.box]
    hi0 = [b for _, b in problem.box]
    # boundary priority: always work on the pending box that holds the current extreme
    counter = 0
    heap_hi: list = []  # (-hi_k, counter, node, lo, hi)
    pending: dict[int, tuple] = {}

    def push(node, lo, hi, depth=0):
        nonlocal counter
        counter += 1
        pending[counter] = (node, lo, hi, depth)
        heapq.heappush(heap_hi, (-float(hi[k]), counter))
        heapq.heappush(heap_lo, (float(lo[k]), counter))

    heap_lo: list = []
    push(tree, lo0, hi0)
    turn = 0
    t0 = time.time()
    while pending and leaves["outside"] + len(pending) < max_leaves:
        heap = heap_hi if turn % 2 == 0 else heap_lo
        turn += 1
        while heap and heap[0][1] not in pending:
            heapq.heappop(heap)
        if not heap:
            continue
        _, key = heapq.heappop(heap)
        node, lo, hi, depth = pending.pop(key)
        # whole box outside?
        corners = engine.certify_outside(lo, hi)
        if corners:
            node.update(status="outside", corners=list(corners))
            leaves["outside"] += 1
            continue
        node, lo, hi, depth = contract(engine, node, lo, hi, leaves, depth)
        widths = [b - a for a, b in zip(lo, hi, strict=True)]
        axis = max(range(len(lo)), key=lambda j: (widths[j], j == k))
        if TARGET_BIAS and widths[k] >= TARGET_BIAS * widths[axis]:
            axis = k  # refine the target axis whenever it is not much narrower
        if widths[axis] <= min_width or depth >= MAX_DEPTH:
            node.update(status="unresolved")
            leaves["unresolved"] += 1
            continue
        mid = (lo[axis] + hi[axis]) / 2
        left, right = {}, {}
        node.update(split=axis, at=mid, children=[left, right])
        llo, lhi = list(lo), list(hi)
        lhi[axis] = mid
        rlo, rhi = list(lo), list(hi)
        rlo[axis] = mid
        push(left, llo, lhi, depth + 1)
        push(right, rlo, rhi, depth + 1)
    for node, _lo, _hi, _depth in pending.values():
        node.update(status="unresolved")
        leaves["unresolved"] += 1
    gen_seconds = time.time() - t0
    # U from the tree: recompute by walking (exact)
    return tree, engine, leaves, gen_seconds


def outer_extent(problem, tree):
    k = problem.target
    stack = [(tree, [a for a, _ in problem.box], [b for _, b in problem.box])]
    lo_k, hi_k = None, None
    while stack:
        node, lo, hi = stack.pop()
        if "split" in node:
            j, at = node["split"], Fraction(node["at"])
            l_hi, r_lo = list(hi), list(lo)
            l_hi[j] = at
            r_lo[j] = at
            stack.append((node["children"][0], lo, l_hi))
            stack.append((node["children"][1], r_lo, hi))
        elif node["status"] != "outside":
            lo_k = lo[k] if lo_k is None else min(lo_k, lo[k])
            hi_k = hi[k] if hi_k is None else max(hi_k, hi[k])
    return (hi_k - lo_k) if lo_k is not None else Fraction(0)


def tree_depth(tree):
    best, stack = 0, [(tree, 0)]
    while stack:
        node, d = stack.pop()
        best = max(best, d)
        for child in node.get("children", []):
            stack.append((child, d + 1))
    return best


def main():
    max_leaves = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    path = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT
    problem = load_certificate(path).problem
    tree, engine, leaves, gen = run(problem, max_leaves)
    upper = outer_extent(problem, tree)
    cert = make_paving_certificate(
        problem, engine.candidates, tree, upper, None,
        provenance={"generator": "studies/contractor_sivia.py",
                    "notes": f"monotone contractor paving, max_leaves={max_leaves}"},
    )
    t = time.time()
    rep = check_certificate(cert, 4)
    replay = time.time() - t
    OUT.mkdir(parents=True, exist_ok=True)
    name = f"{path.stem}_contractor_{max_leaves}.json"
    if rep.verdict is Verdict.VALID:
        dump_certificate(cert, OUT / name)
    summary = {"problem": path.name, "max_leaves": max_leaves, "verdict": rep.verdict.value,
               "upper": str(upper), "upper_float": float(upper),
               "leaves": rep.details.get("leaves"),
               "candidates": len(engine.candidates), "numeric_solves": engine.solves,
               "generation_seconds": round(gen, 1), "replay_seconds": round(replay, 1),
               "certificate": name if rep.verdict is Verdict.VALID else None,
               "reasons": list(rep.reasons)[:3], "tree_depth": tree_depth(tree)}
    print(json.dumps(summary, indent=1))
    with open(OUT / f"{path.stem}_contractor_{max_leaves}.summary.json", "w",
              encoding="utf-8") as f:
        json.dump(summary, f, indent=1)


if __name__ == "__main__":
    main()
