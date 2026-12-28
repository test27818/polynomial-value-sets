"""Recheck two terminal inequalities with exact rational arithmetic."""
from fractions import Fraction as Q


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")

    # V4-084 §6. Exact for k=1..29. The large-k envelope is decreasing.
    hi, lo = Q(6301, 10000), Q(6298, 10000)
    best, at = max((((1-hi**k)**5-24*k**4*(hi**k-lo**k))/(60*k**5), k)
                   for k in range(1, 30))
    assert best < Q(1, 10**9) and Q(1, 60*30**5) < Q(1, 10**9)
    assert (at, int(best*10**15)) == (29, 524319)
    print("V4-084 local max", at, int(best*10**15))
    for base, cap, target in [(6500, Q(296, 7), (3, 40, 107369332)),
                              (6466, Q(524, 13), (1, 39, 10701746))]:
        candidates = []
        for m in range(1, 57):
            t = Q(base-3*m, 10000)
            for n in range(int((cap-Q(3*m, 4))//1)+1):
                assert t >= lo
                gap = t**24/24-Q(2984*n+100*m, 10**11)
                assert gap > 0
                candidates.append((gap, m, n))
        gap, m, n = min(candidates)
        assert (m, n, int(gap*10**15)) == target
        print("V4-084", base, "M,N,scaled margin", m, n, int(gap*10**15))

    # V0-065 final paragraph. This checks the scalar consequence only.
    q = 2**31
    loss = Q("1.0104")*Q(313, q) + Q("0.00000491") + Q(975, q)
    gain = Q(".0104")*(Q(1, 24)-Q(1, 10**10))-Q(".000426")
    assert loss < Q("0.00000553") and gain-loss > Q(2, 10**10)
    print("V0-065 net margin in units of 1e-12", int((gain-loss-Q(2, 10**10))*10**12))
    print("PASS: terminal inequalities only")


if __name__ == "__main__":
    run()
