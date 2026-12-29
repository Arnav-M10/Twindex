"""The integer arithmetic of the second checker's enclosure equals the plain centred form."""
import random
from fractions import Fraction
from math import comb

from twindex_ref.ode import enclose, upper_solution


def centred_form(p, a, b):
    m, r = (a + b) / 2, (b - a) / 2
    shifted = [sum((comb(i, k) * c * m ** (i - k) for i, c in enumerate(p) if i >= k), Fraction(0))
               for k in range(max(1, len(p)))]
    spread = sum((abs(c) * r ** k for k, c in enumerate(shifted) if k), Fraction(0))
    return shifted[0] - spread, shifted[0] + spread


def test_enclosure_equals_the_centred_form():
    rng = random.Random(7)
    for _ in range(400):
        den = (lambda: rng.randrange(1, 50)) if rng.random() < .5 else (
            lambda: 2 ** rng.randrange(60))
        p = [Fraction(rng.randrange(-10 ** 6, 10 ** 6), den()) if rng.random() < .85
             else Fraction(0) for _ in range(rng.randrange(14))]
        a = Fraction(rng.randrange(-40, 40), rng.randrange(1, 40))
        b = a + Fraction(rng.randrange(40), rng.randrange(1, 64))
        assert enclose(p, a, b) == centred_form(p, a, b)


def test_enclosure_contains_the_values():
    p = [Fraction(1, 3), Fraction(-5, 7), Fraction(2), Fraction(-1, 9)]
    a, b = Fraction(-1, 2), Fraction(3, 5)
    lo, hi = enclose(p, a, b)
    for k in range(21):
        x = a + (b - a) * Fraction(k, 20)
        assert lo <= sum(c * x ** i for i, c in enumerate(p)) <= hi


def test_upper_solution_refines_until_a_tight_envelope_is_proved():
    """env' = t + slack against a defect t: cells must be shorter than the slack."""
    def holds(slack):
        env = [[Fraction(1), slack, Fraction(1, 2)]]
        defect = [{(): [Fraction(0), Fraction(1)]}]
        return upper_solution([[{}]], defect, [[Fraction(0)]], [], env, [], Fraction(0),
                              Fraction(1), 8)

    assert holds(Fraction(1, 2000))
    assert not holds(Fraction(0))
    assert not holds(Fraction(-1, 2000))
