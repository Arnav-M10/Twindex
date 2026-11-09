"""Untrusted split proposals. The checker only sees exact interior midpoint splits."""
from fractions import Fraction
from math import isfinite

POLICIES = ('widest', 'normalized-width', 'target-weighted', 'sensitivity-guided')


def choose_axis(box, prior, target, policy='widest', *, forward=None, noise=None,
                target_ties=False):
    """Pick an unfixed axis; deterministic ties and normalized fallback on failed probes.

    Normalized widths are relative to the initial prior. Target-weighted multiplies
    the target's normalized score by two. Sensitivity-guided uses endpoint secants
    through the current midpoint, scoring the largest noise-normalized observable
    change. Those float scores only rank splits, never exclude any point.
    """
    if policy not in POLICIES:
        raise ValueError(f'branching_policy must be one of {POLICIES}')
    widths = [hi-lo for lo, hi in box]
    eligible = [j for j, w in enumerate(widths) if w > 0]
    if not eligible:
        return None
    scores = list(widths)
    if policy != 'widest':
        scores = [w/(b-a) if b > a else Fraction(0)
                  for w, (a, b) in zip(widths, prior, strict=True)]
    if policy == 'target-weighted':
        scores[target] *= 2
    elif policy == 'sensitivity-guided' and forward is not None:
        try:
            center = [(a+b)/2 for a, b in box]
            measured = [0.0]*len(box)
            for j in eligible:
                left, right = list(center), list(center)
                left[j], right[j] = box[j]
                lo, hi = forward(left), forward(right)
                if len(lo) != len(hi) or not len(lo):
                    raise ValueError('invalid probe output')
                bounds = [1]*len(lo) if noise is None else noise
                changes = [abs(float(b)-float(a))/float(n)
                           for a, b, n in zip(lo, hi, bounds, strict=True)]
                if any(not isfinite(v) for v in changes):
                    raise ValueError('nonfinite sensitivity')
                measured[j] = max(changes)
            if any(measured):
                scores = measured
        except (ValueError, RuntimeError, ArithmeticError):
            # A failed heuristic is never an exclusion or a missing subtree.
            pass
    return max(eligible, key=lambda j: (scores[j], target_ties and j == target, -j))
