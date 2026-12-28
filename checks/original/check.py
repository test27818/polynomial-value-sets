# -*- coding: utf-8 -*-
"""题中必要条件的有限核验。Python 3.9+，仅使用标准库。
第一个循环处理有一个全重纤维的情形。第二部分穷举十二次用到的置换群。
数学推导及剩余情形见随附讲义。此程序不以抽样素数代替证明。
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from collections import Counter
from math import gcd, lcm


def partitions(n, lo=2):
    if not n:
        yield ()
    for i in range(lo, n + 1):
        for tail in partitions(n - i, i):
            yield (i,) + tail


@lru_cache(None)
def density(ds):
    # 并集密度的容斥。键为最小公倍数。
    weights = {}
    for e in ds:
        new = weights.copy()
        new[e] = new.get(e, 0) + 1
        for f, w in weights.items():
            k = lcm(e, f)
            new[k] = new.get(k, 0) - w
        weights = new
    return sum(F(w, f) for f, w in weights.items())


def compatible(parts, d):
    # 一组重数来自同一个外层根。假定外层重数 a，该组总和必须是 a*d。
    @lru_cache(None)
    def search(rest, budget):
        if not rest:
            return True
        if (-len(rest)) % d > budget:
            return False
        k = rest[0]
        for a in range(1, k + 1):
            if k % a or k > a*d:
                continue
            options = [(x, c) for x, c in Counter(rest[1:]).items()
                       if x % a == 0 and x <= a*d-k]
            ranges = [range(min(c, (a*d-k)//x) + 1) for x, c in options]
            for counts in product(*ranges):
                cost = d - 1 - sum(counts)
                if cost > budget or sum(x*j for (x, _), j in zip(options, counts)) != a*d-k:
                    continue
                tail = list(rest[1:])
                for (x, _), j in zip(options, counts):
                    for _ in range(j):
                        tail.remove(x)
                if search(tuple(tail), budget - cost):
                    return True
        return False
    result = search(parts, d-1)
    search.cache_clear()
    return result


def check_partitions(limit):
    found = set()
    for n in range(3, limit + 1):
        divisors = [d for d in range(2, n) if n % d == 0]
        if not divisors:
            continue  # 素数次数由讲义中的一般论证处理
        for parts in partitions(n):
            ds = tuple(x for x in sorted(set(parts))
                       if not any(y < x and x % y == 0 for y in parts))
            a = (density(ds) + F(1, n))/2
            if 24 % a.denominator or (len(divisors) + 2)*a <= 1:
                continue
            possible = tuple(d for d in divisors if compatible(parts, d))
            if (len(possible) + 2)*a > 1:
                found.add((n, a, possible))
    for n, a, possible in sorted(found):
        print("n =", n, " alpha =", a, " possible right degrees =", possible, flush=True)
    return found


def compose(f, g):
    return bytes(f[x] for x in g)


def enlarge(H, generators, x):
    # 用左陪集代表广度优先搜索 <H,x>。H 的生成元和 x 都要在左侧相乘。
    generators = generators + [x]
    cosets = [bytes(range(12))]
    K = set(H)
    for u in cosets:
        for g in generators:
            v = compose(g, u)
            if v not in K:
                K.update(compose(v, h) for h in H)
                cosets.append(v)
    return frozenset(K)


def intermediate_groups(d):
    # 数字 i+m*j 表示第 i 个块的第 j 个元素。
    m = 12//d
    W = {bytes(f[i % m]+m*b[i % m][i//m] for i in range(12))
         for f in permutations(range(m))
         for b in product(permutations(range(d)), repeat=m)}
    units = [i for i in range(12) if gcd(i, 12) == 1]
    affine = frozenset(bytes((a*i+b) % 12 for i in range(12))
                       for a in units for b in range(12))
    gens = [bytes((a*i) % 12 for i in range(12)) for a in units if a != 1]
    gens.append(bytes((i+1) % 12 for i in range(12)))
    # 只需仿射群双陪集的一个代表。先将它们逐一加入，再取所得群的并生成群。
    reps = []
    rest = W - affine
    while rest:
        x = rest.pop()
        reps.append(x)
        for h in affine:
            u = compose(h, x)
            rest.difference_update(compose(u, k) for k in affine)
    del W
    queue = [(affine, gens)]
    seen = {affine}
    # 加入一个代表后，所有位于该扩群中的代表均可由这次扩群继续生成。
    # 为穷尽所有中间群，按单生成扩群的大小排序，只跳过包含已知真中间群的分支。
    simple = sorted([(enlarge(affine, gens, x), x) for x in reps], key=lambda t: len(t[0]))
    for H, generators in queue:
        yield H
        tried = []
        for M, x in simple:
            if x in H or any(y in M for y in tried):
                continue
            K = M if H == affine else enlarge(H, generators, x)
            tried.append(x)
            if K not in seen:
                seen.add(K)
                queue.append((K, generators + [x]))


def check_12(d):
    count = 0
    answers = set()
    for group in intermediate_groups(d):
        count += 1
        a = F(sum(any(i == x for i, x in enumerate(g)) for g in group), len(group))
        if 24 % a.denominator == 0:
            answers.add(str(a))
    print("n = 12, d =", d, " groups =", count, " fractions =", sorted(answers), flush=True)
    return count, answers


if __name__ == "__main__":
    rows = check_partitions(59)
    assert {(n, str(a)) for n, a, _ in rows} == {
        (4, "3/8"), (6, "1/3"), (12, "5/24"), (12, "7/24"), (12, "3/8"), (28, "3/8")}
    assert all(ds == (2,) for n, a, ds in rows if n == 28)
    for block, expected in [(2, (12, {"1/4"})), (3, (14, {"1/4", "5/12"})),
                            (4, (11, {"1/4", "5/12"}))]:
        result = check_12(block)
        assert result == expected
    print("All checks passed.")
