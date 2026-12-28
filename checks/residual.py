"""Recheck the common multiplicity support of the two residual profiles.

The profile exclusion uses the mathematical upper bound of V5-006, section 4.
No assertion here proves the structural hypotheses of V5-005 or V5-006.
"""
from fractions import Fraction as F
from itertools import combinations
from math import lcm


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    E = (6, 9, 10, 15, 25, 57, 128)
    # Recompute the union density directly instead of using the recursion
    # from the sieve. There are 2^7-1 nonempty subsets.
    beta = sum(F((-1)**(r+1), lcm(*items))
               for r in range(1, len(E)+1) for items in combinations(E, r))
    t = 12 * (beta + F(1, 22800))
    assert t == 4
    p = 5
    cap = 24*(F(1, p)-F(1, p**2)+F(1, 2*p**3))
    assert cap == F(492, 125) and cap < t
    print("n=22800, beta =", beta, "t =", t, "V5-006 cap =", cap)
    print("PASS: both reported templates have t above the cap")


if __name__ == "__main__":
    run()
