"""Enumerate AGL(1,Z/12Z) <= H <= S_d wr S_(12/d) by coset closure.

A point is an integer 0..11. Congruence modulo 12/d defines the blocks.
A permutation p is represented by bytes(p(0),...,p(11)). q.translate(tab(p))
is the product p after q. Only the Python standard library is used.
"""
from collections import deque
from fractions import Fraction
from itertools import permutations, product
from math import factorial


def tab(p):
    return p + bytes(range(12, 256))


def wreath(d):
    b = 12 // d
    local = list(permutations(range(d)))
    for sigma in permutations(range(b)):
        for maps in product(local, repeat=b):
            yield bytes(sigma[x % b] + b * maps[x % b][x // b] for x in range(12))


def enumerate_groups(d):
    A = [bytes((a*x+c) % 12 for x in range(12))
         for a in (1, 5, 7, 11) for c in range(12)]
    # Each left coset xA is one state. Count actual elements with fixed points, since
    # having a fixed point need not be constant even within one state.
    index, reps, fixed = {}, [], []
    for x in wreath(d):
        if x in index:
            continue
        i = len(reps)
        reps.append(x)
        t = tab(x)
        coset = [a.translate(t) for a in A]
        for p in coset:
            index[p] = i
        fixed.append(sum(any(p[j] == j for j in range(12)) for p in coset))
    size = factorial(d)**(12 // d) * factorial(12 // d)
    assert len(index) == len(A) * len(reps) == size
    assert reps[0] == bytes(range(12))

    # Merge left A-orbits of states, obtaining double cosets A x A.
    orbits, orbit_of = [], {}
    for i, x in enumerate(reps):
        if i in orbit_of:
            continue
        block = sorted({index[x.translate(tab(a))] for a in A})
        for j in block:
            orbit_of[j] = len(orbits)
        orbits.append(block)
    assert orbits[0] == [0]
    cardinality = [len(A)*len(block) for block in orbits]
    favorable = [sum(fixed[j] for j in block) for block in orbits]

    # For a chosen generator and a whole double coset, store every possible
    # target double coset. A left multiplication closes the target orbit.
    edges = []
    for source in orbits:
        t = tab(reps[source[0]])
        edges.append([tuple(sorted({orbit_of[index[reps[j].translate(t)]]
                                     for j in block})) for block in orbits])

    def generated(gens):
        seen, stack = {0}, [0]
        while stack:
            state = stack.pop()
            for g in gens:
                for k in edges[g][state]:
                    if k not in seen:
                        seen.add(k)
                        stack.append(k)
        return frozenset(seen)

    # Every intermediate subgroup is a union of double cosets containing A.
    # If the current subgroup is proper in a target, adjoining one new
    # double-coset representative from that target stays inside the target.
    first = frozenset({0})
    queue = deque([(first, ())])
    groups = {first}
    while queue:
        states, gens = queue.popleft()
        for j in range(1, len(orbits)):
            if j in states:
                continue
            bigger = generated(gens+(j,))
            assert states < bigger and j in bigger
            if bigger not in groups:
                groups.add(bigger)
                queue.append((bigger, gens+(j,)))
    assert frozenset(range(len(orbits))) in groups
    fractions = set()
    for states in groups:
        order = sum(cardinality[i] for i in states)
        assert size % order == 0 and order % len(A) == 0
        prob = Fraction(sum(favorable[i] for i in states), order)
        if 24 % prob.denominator == 0:
            fractions.add(prob)
    return len(groups), sorted(map(str, fractions))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    expected = {2: (12, ['1/4']), 3: (14, ['1/4', '5/12']), 4: (11, ['1/4', '5/12'])}
    for d, ref in expected.items():
        result = enumerate_groups(d)
        print("block size", d, "groups and eligible proportions", result)
        assert result == ref
    print("PASS: degree 12 intermediate groups")


if __name__ == "__main__":
    main()
