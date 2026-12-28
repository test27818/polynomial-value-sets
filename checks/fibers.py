"""Exact necessary-condition screen for finite exceptional fibers, 3 <= n < 60.

This is a new implementation of section 3.2, not the historical check.py.
All scores are integers or fractions. It tests necessary conditions only.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from itertools import groupby, product


def partitions(n, floor=2):
    if n == 0:
        yield ()
        return
    if n >= floor:
        yield (n,)
    for v in range(floor, n//2+1):
        for tail in partitions(n-v, v):
            yield (v,)+tail


@lru_cache(None)
def density(support):
    # Indicator of a union of divisibility classes. Its product with 1_{e|m}
    # replaces each old denominator d by lcm(d,e).
    coeff = {}
    for e in support:
        if any(e % d == 0 for d in coeff):
            continue
        nxt = coeff.copy()
        nxt[e] = nxt.get(e, 0) + 1
        for d, value in coeff.items():
            z = lcm(e, d)
            nxt[z] = nxt.get(z, 0) - value
        coeff = {d: v for d, v in nxt.items() if v}
    return sum((F(v, d) for d, v in coeff.items()), F(0))


def allows(fiber, d):
    # A group with outer multiplicity a consists of multiples of a, with
    # sum ad. It consumes d - (group size) critical multiplicities.
    values, counts = zip(*[(v, len(list(it))) for v, it in groupby(fiber)])

    @lru_cache(None)
    def test(left, budget):
        if not any(left):
            return True
        if sum(left) % d and d - sum(left) % d > budget:
            return False
        start = next(i for i, m in enumerate(left) if m)
        cap = min(sum(left), d)
        for group in product(*(range(int(i == start), m+1) for i, m in enumerate(left))):
            k = sum(group)
            if k > cap or d-k > budget:
                continue
            total = sum(v*c for v, c in zip(values, group))
            a, r = divmod(total, d)
            if r or not a or any(c and v % a for v, c in zip(values, group)):
                continue
            rest = tuple(u-v for u, v in zip(left, group))
            if test(rest, budget-d+k):
                return True
        return False

    return test(counts, d-1)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    expected = {
        (4, '3/8', (2,)), (6, '1/3', (2, 3)),
        (12, '5/24', (2, 3, 4)), (12, '7/24', (2, 3, 4, 6)),
        (12, '7/24', (2, 3, 6)), (12, '7/24', (2, 6)),
        (12, '7/24', (3, 6)), (12, '3/8', (2,)), (28, '3/8', (2,))
    }
    found = set()
    total = 0
    for n in range(3, 60):
        divisors = tuple(d for d in range(2, n) if n % d == 0)
        for fiber in partitions(n):
            total += 1
            b = density(tuple(dict.fromkeys(fiber)))
            num = 12 * (b.numerator*n+b.denominator)
            t, r = divmod(num, b.denominator*n)
            if r or (2+len(divisors))*t <= 24:
                continue
            honest = tuple(d for d in divisors if allows(fiber, d))
            if (2+len(honest))*t > 24:
                found.add((n, str(F(t, 24)), honest))
    assert [n for n in range(3,60) if 12 % n == 0] == [3,4,6,12]
    for row in sorted(found, key=lambda z:(z[0], F(z[1]), z[2])):
        print(*row)
    assert found == expected, (found-expected, expected-found)
    print("PASS:", total, "partitions checked;", len(found), "distinct intermediate rows")


if __name__ == "__main__":
    run()
