"""Test the eight examples on a finite prime range. No fitted constants."""
from fractions import Fraction
from math import isqrt


EXAMPLES = (
    ((1,), Fraction(0)),
    ((1, 0), Fraction(1)),
    ((1, 0, 0), Fraction(1, 2)),
    ((1, 0, -3, 0), Fraction(2, 3)),
    ((1, 0, -4, 0, 4), Fraction(3, 8)),
    ((1, -1, 0, 0, 0), Fraction(5, 8)),
    ((1, 0, -6, 0, 9, 0, 0), Fraction(1, 3)),
    ((1, 6, 25, 0, 0, 0, 0), Fraction(7, 12)),
)


def value(coefficients, x, p):
    a = 0
    for c in coefficients:
        a = (x*a+c) % p
    return a


def run(limit=2000):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    primes = [p for p in range(2, limit+1)
              if all(p % d for d in range(2, isqrt(p)+1))]
    print("prime count", len(primes), "limit", limit)
    for coeff, alpha in EXAMPLES:
        deviations = []
        for p in primes:
            size = len({value(coeff, x, p) for x in range(p)})
            deviations.append((abs(size-alpha*p), p))
        maximum, witness = max(deviations)
        print(len(coeff)-1, alpha, "max absolute error", maximum, "at", witness)
        assert maximum <= 4
    print("PASS: finite sample only")


if __name__ == "__main__":
    run()
