"""V5-005. Necessary-condition sieve for the bounded prime-image problem.
Python 3.10+, stdlib only. Usage: python3 V5-005-check.py [upper]
PASS excludes all 60 <= n <= upper under the inputs listed in V5-005.
A residual record is only a necessary profile, not a polynomial.
"""
from functools import lru_cache
from itertools import product, permutations
from math import gcd, lcm, prod
from collections import Counter
from fractions import Fraction as Fr

@lru_cache(None)
def fac(n):
    t,d=n,2
    res=[]
    while d*d<=t:
        if t%d==0:
            e=0
            while t%d==0: t//=d;e+=1
            res.append((d,e))
        d+=1 if d==2 else 2
    if t>1:res.append((t,1))
    return dict(res)
def prime(d): return fac(d)=={d:1}
@lru_cache(None)
def divs(n):
    return sorted(prod(x) for x in product(*([p**i for i in range(v+1)] for p,v in fac(n).items())))
@lru_cache(None)
def mult(n,lo=2):
    if n==1:return [()]
    if n<lo:return []
    return [(d,)+tail for d in divs(n) if d>=lo for tail in mult(n//d,d)]
@lru_cache(None)
def floorlog(d,q):
    k=0
    while d>=q:k+=1;d//=q
    return k
def mand(n):
    # q^v required on some E. 2 reduced by 1 since post F optional doubling
    return {q:a for q,a in fac(n).items() if not(q==3 and a==1)}
def pure_forced(H,M):
    forced={2}
    while True:
        before=len(forced)
        for q,need in M.items():
            cap=sum(int(d==q) if d in forced else floorlog(d if prime(d) else d-1,q) for d in H)
            if cap<need:return None
            if cap==need and q in H:forced.add(q)
        if len(forced)==before:return forced
def profiles(N):
    for n in range(64,N+1,16):
        S=fac(n); M=mand(n)
        for p,b in S.items():
            if p==2 or p>23 or b<2:continue
            for L in (6,4):
                if n%(p*L):continue
                for d0 in divs(n//(p*L)):
                    if all(q in (2,p) for q in fac(d0)) and not(L==6 and p!=3 and 2 not in fac(d0)):continue
                    d=d0*p;f=n//(L*d)
                    # costs
                    if sum(q**e for q,e in M.items())>f:continue
                    for H in mult(f):
                        if L==6 and 2 not in H and d0%2:continue
                        if L==4 and not(2 in H or d0%3==0):continue
                        forced=pure_forced(H,M)
                        if forced is None:continue
                        yield n,p,L,d,H,tuple(sorted(forced))
def costcheck(tup):
    n,p,L,d,H,forced=tup
    M=mand(n)
    caps=[{q:(int(y==q) if y in forced else floorlog(y if prime(y) else y-1,q)) for q in M} for y in H]
    req=[{q:max(v+cap[q]-sum(c[q] for c in caps),0) for q,v in M.items()} for cap in caps]
    for y,r in zip(H,req):
        if sum(q**e for q,e in r.items() if e)>y:return False
    return True
def maxrank(H,L,d0): # upper A rank of B
    S={1}
    for x in sorted(H,reverse=True):
        S|={x*z for z in S}
    S={u*v*w for u in S for v in divs(L) for w in divs(d0)}
    r=len(S)
    if all(x%2==0 for x in H):
        if L==6 and d0==1:r=min(r,len(H)+4)
        if L==4 and prime(d0) and d0%2:r=min(r,len(H)+5)
    return r
def cands(N):
    for x in profiles(N):
        n,p,L,d,H,forced=x
        if not costcheck(x):continue
        r=maxrank(H,L,d//p)
        if r*(23//p)<=24:continue
        yield x
def minimal(C):
    S=[]
    for e in sorted(C):
        if not any(e%f==0 for f in S): S.append(e)
    return tuple(S)
@lru_cache(250000)
def beta(E):
    if not E:return Fr(0)
    e,*r=E
    return beta(tuple(r))+(1-beta(minimal([x//gcd(x,e) for x in r])))/e
def semigroup(n,A):
    if not n:return True
    if n<0:return False
    if not A or n<A[0]:return False
    if any(n%x==0 for x in A):return True
    bits=1
    for x in A:
        while x<=n:
            bits|=bits<<x
            x*=2
    return bool(bits>>n&1)
def addparts(d,u,tail,M,targets):
    T=tuple(u*e for e in tail)
    base=lcm(*T)
    powers=[p**b for p,b in fac(M).items()]
    needed=tuple(sorted((q for q in powers if base%q),reverse=True))
    gaps=d-u
    if sum(needed)>gaps:return
    if any(any(q>t and q%t==0 for q in powers) for t in T):
        # A raw tail term strictly dividing a required prime power always masks it.
        return
    def allowed(c):
        if u and not u%c:return False
        if any(c%t==0 for t in T):return False
        if any(y>c and y%c==0 for y in powers):return False
        if targets and c*targets[-1]<1:return False
        return True
    opts=tuple(c for c in range(2,gaps+1) if allowed(c))
    def required(B,rest,left):
        if not left:
            pool=tuple(c for c in opts if c<=rest and all(c%v and v%c for v in B))
            yield from expand(B,rest,pool)
            return
        if sum(left)>rest:return
        for c in opts:
            if c>rest:break
            if c%left[0]:continue
            if any(c%v==0 or v%c==0 for v in B):continue
            yield from required(B+(c,),rest-c,tuple(y for y in left if c%y))
    def expand(B,rest,pool):
        E=minimal(T+B)
        if targets:
            b=beta(E)
            if b>targets[-1]:return
            if b in targets and gcd(u,*B)==1 and lcm(*E)%M==0 and semigroup(rest,E):
                yield E
            if b==targets[-1]:return
            tau=next(t for t in targets if t>b)
        elif gcd(u,*B)==1 and lcm(*E)%M==0 and semigroup(rest,E):
            yield E
        for i,c in enumerate(pool):
            if c>rest:break
            if targets:
                # Upper bound: put the cheapest admissible distinct extra terms first.
                rem=rest
                a1=b.denominator-b.numerator
                b1=b.denominator
                for z in pool[i:]:
                    if z>rem:break
                    a1*=z-1;b1*=z;rem-=z
                    if (b1-a1)*tau.denominator>=tau.numerator*b1:break
                if (b1-a1)*tau.denominator<tau.numerator*b1:break
            more=tuple(z for z in pool[i+1:] if z<=rest-c and z%c)
            yield from expand(B+(c,),rest-c,more)
    yield from required((),gaps,needed)
def cores(H,forced,M,targets=()):
    if not H:return {(1,)} if M==1 else set()
    d,*R=H
    ans=set()
    if M==1:ans.add((1,))
    if targets and targets[0]>=1:return ans
    if prime(d):
        rem=M//gcd(M,d)
        t1=tuple(y*d for y in targets)
        for e in cores(R,forced,rem,t1):
            ans.add(tuple(d*x for x in e))
    if d in forced:return ans
    cap=prod(q**floorlog(d-1,q) for q in fac(M))
    req=M//gcd(cap,M)
    if req==1:ans.update(addparts(d,0,(),M,targets))
    for tail in cores(R,forced,req):
        if tail==(1,):continue
        for u in range(1,d-1):
            ans.update(addparts(d,u,tail,M,targets))
    return ans
def exact(x):
    n,p,L,d,H,forced=x;M=2*prod(q**z for q,z in mand(n).items())
    rank=maxrank(H,L,d//p)
    targets=tuple(Fr(t,12)-Fr(1,n) for t in range(24//rank+1,23//p+1))
    coll=set()
    for order in set(permutations(H)):
        coll.update(cores(order+(2,),forced,M,targets))
    good=[]
    for E in coll:
        v=12*(beta(E)+Fr(1,n))
        if v.denominator>1 or v>11 or v*p>=24 or v*rank<=24:continue
        good.append((E,int(v)))
    return len(coll),good

def main(limit):
    stats=Counter();degrees=set()
    residues=[]
    for x in cands(limit):
        n,p,L,d,H,forced=x
        degrees.add(n)
        stats['templates']+=1
        stats['max_degree']=max(stats['max_degree'],max(H))
        stats['orders']+=len(set(permutations(H)))
        cnt,good=exact(x)
        stats['complete']+=cnt
        stats['passes']+=len(good)
        if good:
            residues.append((x,good))
    stats['distinct_n']=len(degrees)
    print(limit,dict(stats))
    for x in residues:print(x)
    return not residues

if __name__=='__main__':
    from sys import argv
    limit=int(argv[1]) if len(argv)>1 else 24000
    print('PASS' if main(limit) else 'UNRESOLVED')
