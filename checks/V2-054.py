from fractions import Fraction as F
from math import comb, factorial, prod, isqrt
from itertools import combinations,product
import numpy as np
C=10**9
H=120
I=range(H)
q=[367827,367943,183939,61312,15327,3064,509,71,8]
def conv(v,q,D=None):
    if D is None:D=sum(q)
    return [sum(x*v[k-j] for j,x in enumerate(q[:k+1]))//D
            for k in range(len(v))]
def matrix(q):
    M=[[C]+[0]*(H-1)]
    for k in range(1,H):M.append(conv(M[-1],q,C))
    return np.array(M,dtype=np.int64)
def T(f,M=None):
    if M is None:M=ordmat
    return ((M@np.array(f,dtype=np.int64))//C).tolist()
ordmat=matrix([x*(C//10**6) for x in q])
e=sum(F((-1)**j,factorial(j)) for j in range(16))
qb=[]
for j in range(11):
    m=14-j
    qb.append(int((e-F(1,factorial(m+1))-F(m-1,factorial(m)))*C/factorial(j)))
bigmat=matrix(qb)
assert 0<=min(qb) and sum(qb)<=C
def dot(v,w):
    return sum(x*y for x,y in zip(v,w))//C
def hull(u,d=1):
    stack=[]
    for x,y in enumerate(u+[0]):
        x*=d
        while len(stack)>=2:
            (a,b),(c,e)=stack[-2:]
            if (e-b)*(x-c)<(y-e)*(c-a):break
            stack.pop()
        stack.append((x,y))
    z=[]
    for (a,b),(c,e) in zip(stack,stack[1:]):
        z.extend((b*(c-j)+e*(j-a))//(c-a) for j in range(a,c))
    assert len(z)>=H
    return z[:H]
def half(w):
    k=len(w)-1
    return min(w[a] if a==b else ((2*b-k)*w[a]+(k-2*a)*w[b])//(2*(b-a))
               for a in range(k//2+1) for b in range((k+1)//2,k+1))
def tab(v,q):
    return [C*x//q for x in v]+[0]*(H-len(v))
def lower(*a):return hull(list(map(min,*a)))
def pad(z):return z+[0]*(H-len(z))
a=tab([2187,1458,972,648,405,270,162,81,16],2187)
def syn(law):
    v=[C,0,0,0,0]
    g=[]
    for i in range(H//2):
        g.append(dot(v,a[::2]));v=conv(v,law)
    return hull(g,2)
laws=[[1,0,1],[3,8,0,0,1],[144,80,135,0,0,0,0,0,0,0,1],[20,24,15,0,0,0,1]]
V=[[C]*(k+1) for k in range(20)]
def profiles(v,i,k,m):
    if k>=len(V):return
    V[k][m]=min(V[k][m],dot(v,a))
    for j in range(i,4):
        profiles(conv(v,laws[j]),j,k+1,m+(j==0))
profiles([C]+[0]*8,0,0,0)
proj=hull(pad([half(w) for w in V]))
def moments(a,h,d,cap):
    y=a+[F(0)]*(H-len(a))
    out=[0]*H
    for k in range(cap):
        pm=[F(comb(k,j)*(d-1)**(k-j),d**k) for j in range(k+1)]
        for R in combinations(range(k+1),min(h,k)+1):
            w=[F(0)]*(k+1)
            for i in R:
                if not y[i]:continue
                for j in range(k+1):
                    a0=y[i]
                    for l in R:
                        if l!=i:a0*=F(j-l,i-l)
                    w[j]+=a0
            if all(x<=y[j] for j,x in enumerate(w)):
                out[k]=max(out[k],int(C*sum(p*x for p,x in zip(pm,w))))
    return out
x33=hull(moments([F(1),F(2,9)],3,3,10))
# T5 right tail
p=[125-25*k+5*comb(k,2)-comb(k,3) for k in I]
s=[25*k-10*comb(k,2)+3*comb(k,3) for k in I]
x=T(a);y=T(hull([max(0,b)*C//125 for b in p]))
big5=hull([half([x[u]*y[k-u]//C for u in range(k+1)]) for k in I])
def prcost(f,r):
    g=f[:];z=[]
    for j in I:
        if j and r==6:
            g=[min((w+y)//2,(20*w+24*x+15*y+u)//60)
               for w,x,y,u in zip(g,g[1:]+[0],g[2:]+[0]*2,g[6:]+[0]*6)]
        if j and r==9:
            g=[min((2*w+3*x+z0)//6,(224*w+63*x+216*y+u)//504)
               for w,x,y,z0,u in zip(g,g[1:]+[0],g[2:]+[0]*2,g[3:]+[0]*3,g[9:]+[0]*9)]
        z.append(g[0])
    return z
def tcost(fn):
    out=[0]*H
    for l in range(0,201,2):
        v=[min(max(0,(a[t]*p[k-t]+a[t+5]*s[k-t])//125)+l*t*(C//1000)
               for t in range(min(9,k)+1)) for k in I]
        y=fn(v)
        out=[max(out[k],y[k]-l*k*(C//2000)) for k in I]
    return hull(out)
small5=tcost(hull)
# Q as in V2-034
def weights():
    rows=[]
    for k in I:
        for i in range(k%2,k+1,2):
            for j in range(i,k+1,2):
                if i*i<=k<=j*j:
                    rows.append((k,k-i,k+i,k-j,k+j,j*j-k,k-i*i,j*j-i*i))
    return np.array(rows,dtype=np.int64).T
K0,I0,I1,J0,J1,M0,M1,D0=weights()
def sym(f):
    v=np.array(f+[0]*H,dtype=np.int64)
    r=v[I0]+v[I1]
    w=np.where(D0==0,r,(M0*r+M1*(v[J0]+v[J1]))//np.maximum(1,D0))
    h=np.full(H,C,dtype=np.int64)
    np.minimum.at(h,K0,w//2)
    return hull(h.tolist())
def opQ(f):
    return sym(f)
# Rows with binomial moments
def vertices(n,den=3):
    e=n*den**2
    e2=n*(n-1)*den+e
    e3=n*(n-1)*(n-2)+3*n*(n-1)*den+e
    m=den**3
    if n<3:return [[(j,comb(n,j)*(den-1)**(n-j),den**n) for j in range(n+1)]]
    def L(a,b,c):return e3-(a+b+c)*e2+(a*b+b*c+c*a)*e-a*b*c*m
    v=[]
    for s in combinations(range(n+1),4):
        r=[]
        for i,x in enumerate(s):
            o=s[:i]+s[i+1:]
            num=L(*o);dn=m*prod(x-y for y in o)
            if dn<0:num=-num;dn=-dn
            if num<0:break
            r.append((x,num,dn))
        else:v.append(r)
    return v
def coeff(j,d=3):
    Z=vertices(j,d)
    z=np.zeros((len(Z),j+1),dtype=np.int64)
    for i,v in enumerate(Z):
        for r,n,d in v:z[i,r]=n*C//d
    assert np.all(z>=0) and max(z.sum(axis=1))<=C
    return z
matv=[coeff(j) for j in range(15)]
def gain(f,d=3):
    y=np.array(f,dtype=np.int64)
    k=np.arange(H)[:,None]
    z=np.r_[1-H:0,1:(d-1)*H][None,:]
    Fz=np.array(f+[0]*((d-1)*H),dtype=np.int64)[np.maximum(0,k+z)]
    slope=(np.r_[y[1:],0]-np.r_[C,y[:-1]])[:,None]
    sec=(np.r_[y[1:],0]+np.r_[C,y[:-1]]-2*y)[:,None]
    R=(2*(Fz-y[:,None])-slope*z)//(z*z)
    good=(k+z>=0)&(z<=(d-1)*k)
    out=np.zeros(H,dtype=np.int64)
    for v in (0,4,8,12,16,20,25,30,40,50,60,75,100,130,160,200,250,300):
        c=np.min(np.where(good,R*1000+v*sec*(z-d+2),10**16),axis=1)//1000
        out=np.maximum(out,c)
    out[0]=0
    return out
def build(f):
    n=len(f)
    G=gain(pad(f))[:n]
    U=np.array(f,dtype=np.int64)+np.arange(n)[:,None]*G
    a=np.array(f+[0]*(2*n),dtype=np.int64)
    for j,Lj in enumerate(matv):
        m=np.array([a[3*i:3*i+n-j] for i in range(j+1)])
        U[j,j:]=np.maximum(U[j,j:],(Lj@m).min(axis=0)//C)
    U[np.tril_indices(n,-1)]=C
    assert 0<=U.min() and U.max()<=C
    return U
lam=[0]+[4*((C*33**i)//(2000000*25**i)) for i in range(44)]
def mark(U,w):
    n=len(U)
    k=np.arange(n)
    Z=np.maximum(0,k[None,:]-k[:,None])
    a=np.zeros(H,dtype=np.int64)
    for t in lam:
        g=(U+t*Z).min(axis=0)
        y=hull(g.tolist(),w)
        if w==2:y=opQ(y)
        a=np.maximum(a,np.array(y,dtype=np.int64)-(t//(2*w))*np.arange(H))
    return hull(a.tolist())
def charge(f,both=False):
    U=build(f)
    c=mark(U,1)
    g=U.diagonal().tolist()
    W=build(f[::2])
    pair=hull([half(W[:k+1,k].tolist()) for k in range(H//2)],2)
    r=lower(c,pair,prcost(f,6),prcost(f,9))
    return r,c,hull(g),mark(W,2) if both else None
# State: ordinary T, Q alone, C alone, Q and C jointly, pure X3 alone.

n=H//2
def weights2():
 r=[]
 for y in range(n):
  for p in range(y+1):
   for a in range(p%2,p+1,2):
    if a*a>p:break
    for b in range(a,p+1,2):
      if b*b>=p:r.append((p*n+y,y-a,y+a,y-b,y+b,b*b-p,p-a*a,b*b-a*a))
 return np.array(r,dtype=np.int64).T
idx,lo,hi,l2,h2,m2,m3,s2=weights2()
def inner(f):
  v=np.array(f[::2]+[0]*n,dtype=np.int64);r=v[lo]+v[hi]
  w=np.where(s2==0,r,(m2*r+m3*(v[l2]+v[h2]))//np.maximum(1,s2))
  out=np.full(n*n,C,dtype=np.int64)
  np.minimum.at(out,idx,w//2)
  return out.reshape(n,n)
def pair(W):return hull([half(W[:k+1,k].tolist()) for k in range(n)],2)
def full(s):return hull(s.tolist(),2)

def improved(f,W):
 n=len(W)
 y=np.arange(H)
 x=np.array(f[::2]+[0]*n,dtype=np.int64)
 c=np.r_[0,np.maximum(0,W[1,1:]-W[0,1:]),np.zeros(H,dtype=np.int64)]
 c[0]=c[1]
 out=np.zeros(H,dtype=np.int64)
 for a,b in [(1,1),(2,2),(2,1),(1,2)]:
    i=np.array([isqrt(j) for j in I])
    yl=np.maximum(1,(y-a*i+1)//2)
    yr=np.minimum(H,np.maximum(yl+1,(y+b*i+2)//2))
    mu=(c[yr]-c[yl])//(yr-yl)
    mu=np.minimum(mu,0)
    off=c[yl]-mu*yl
    L=off[:,None]+mu[:,None]*y
    R=-np.maximum(0,L)*y
    R[:,:n]=np.min(W[None,:,:]-L[:,None,:n]*y[None,:n,None]+(np.tril(np.ones((n,n),dtype=np.int64),-1)[None,:,:]*10**14),axis=1)
    s=R[K0,I0//2]+R[K0,I1//2]
    t=R[K0,J0//2]+R[K0,J1//2]
    term=np.where(D0==0,s,(M0*s+M1*t)//np.maximum(1,D0))
    h=np.full(H,10**13,dtype=np.int64)
    np.minimum.at(h,K0,term//2)
    # p mean k/4; yp mean k(k+1)/8
    out=np.maximum(out,h+(2*off*y+mu*y*(y+1))//8)
 return lower([C]*H,hull(np.maximum(np.array(out),np.array(sym(f))).tolist()))
def smallh(f):
 v=np.array(f+[0]*(2*H),dtype=np.int64)
 beta=np.full(H,C,dtype=np.int64)
 v0=np.array(f,dtype=np.int64)
 for j in range(1,H):
    v=(v[:-2]+v[2:])//2
    beta[j:]=np.minimum(beta[j:],(v[:H-j]-v0[j:])//j)
 return hull((v0+np.maximum(0,beta)*np.arange(H)//2).tolist())
def weak(W):
 a=np.zeros(H,dtype=np.int64)
 Z=np.maximum(0,np.arange(n)[None,:]-np.arange(n)[:,None])
 for t in lam:
   g=(W+t*Z).min(axis=0)
   y=smallh(opQ(hull(g.tolist(),2)))
   a=np.maximum(a,np.array(y,dtype=np.int64)-(t//4)*np.arange(H))
 return hull(a.tolist())

def extra(f):
 W=inner(f)
 s=pair(W)
 t=lower(improved(f,W),weak(W),full(W.diagonal()))
 return s,t


mvc={d:[coeff(j,d) for j in range(15)] for d in (2,5,6)}
def bv(f,d):
 n=len(f)
 v=np.array(f+[0]*(d*n),dtype=np.int64)
 U=v[None,:n]+np.arange(n)[:,None]*gain(pad(f),d)[:n]*(d-1)//2
 for j,Lj in enumerate(mvc[d]):
    p=np.array([v[d*i:d*i+n-j] for i in range(j+1)])
    U[j,j:]=np.maximum(U[j,j:],(Lj@p).min(axis=0)//C)
 U[np.tril_indices(n,-1)]=C
 return U
def pure6(f):
 return lower(hull(bv(f[::3],2).diagonal().tolist(),3),
              hull(build(f[::2]).diagonal().tolist(),2))
def t12(f):
 U=bv(f[::2],6)
 return lower(improved(f,U),weak(U))
def join(f,U):
  # U[p,y] with y possibly up to 119; n=H//2 is number kept.
  y=np.arange(H); x=np.arange(n)
  X=np.array(f[::2]+[0]*n,dtype=np.int64)
  c=np.r_[0,np.maximum(0,U[1,1:]-X[1:n]),np.zeros(H,dtype=np.int64)]
  c[0]=c[1]
  out=np.zeros((n,n),dtype=np.int64)
  for a,b in [(1,1),(2,2),(2,1),(1,2),(1,3)]:
    i=np.array([isqrt(j) for j in range(n)])
    yl=np.maximum(1,x-a*i);yr=np.minimum(H,np.maximum(yl+1,x+b*i))
    mu=(c[yr]-c[yl])//(yr-yl)
    mu=np.minimum(mu,0); off=c[yl]-mu*yl
    L=off[:,None]+mu[:,None]*y
    R=-np.maximum(0,L)*y
    R[:,:n]=np.min(U[None,:,:]-L[:,None,:n]*y[None,:n,None]+(np.tril(np.ones((n,n),dtype=np.int64),-1)[None,:,:]*10**14),axis=1)
    j=idx%n
    s=R[j,lo]+R[j,hi]
    t=R[j,l2]+R[j,h2]
    val=np.where(s2==0,s,(m2*s+m3*t)//np.maximum(1,s2))
    h=np.full(n*n,10**13,dtype=np.int64)
    np.minimum.at(h,idx,val//2)
    h=h.reshape(n,n)
    h[np.tril_indices(n,-1)]=0
    out=np.maximum(out,h+((off+mu*x)*x+mu*x[:,None])//2)
  out=np.maximum(out,inner(f))
  out[np.tril_indices(n,-1)]=C
  return out


def one(name,f,m):
 O=[];Q=[];R=[];V=[];A=[];B=[]
 for i in range(m+1):
  y=f if not i else hull(T(O[-1]));O.append(y);x=opQ(y)
  if i:x=lower(x,T(Q[-1]))
  Q.append(x)
  z,c,p,j=charge(y,True)
  if i:z=lower(z,T(R[-1]),T(B[-1],bigmat))
  B.append(c);R.append(z)
  v,a,s,_=charge(x); v=lower(v,opQ(z),j)
  if i:v=lower(v,T(V[-1]),T(A[-1],bigmat))
  V.append(v);A.append(lower(a,j))
 print(name,*[C-l[m][1] for l in [O,Q,R,V]],flush=True)

from itertools import combinations_with_replacement
def trueP5(L=14):
    out=[]
    for k in range(L):
        out.append([])
        for wp in combinations_with_replacement(range(3),k):
            v=[C]+[0]*12
            for j in wp:v=conv(v,laws[j])
            out[-1].append(v)
    def fac(i,j):return max(0,(a[i]*p[j]+a[i+5]*s[j])//125)
    M=np.array([[fac(i,j) for j in range(13)] for i in range(13)],dtype=np.int64)
    best=[]
    for k in range(L):
        Y=[]
        for j in range(k+1):
            z=[((np.array(x,dtype=np.int64)@M)//C).tolist() for x in out[j]]
            Y.append(min(dot(y,row) for row in z for y in out[k-j]))
        best.append(half(Y))
    return hull(pad(best))
p5tail=trueP5()
from functools import lru_cache
from itertools import permutations
S=matrix([C//4,C//2,C//4])
def price(g,c):
    if c=='P':return hull(T(g,S))
    if c=='H':return hull(T(g))
    if c=='Q':return sym(g)
    if c=='C':return charge(g)[0]
    if c=='D':return extra(g)[1]
    if c=='d':return pair(inner(g))
    if c=='L':return mark(build(g[::2]),2)
    if c=='l':return pair(build(g[::2]))
    if c=='R':return t12(g)
    if c=='r':return pair(bv(g[::2],6))
    if c=='J' or c=='j':
        m=join(g,build(g[::2]))
        if c=='j':return pair(m)
        return lower(improved(g,m),weak(m),full(m.diagonal()))
    if c=='s':
        U=build(g)
        z=np.arange(H)
        Z=np.maximum(0,z[None,:]-z[:,None])
        a=np.zeros(H,dtype=np.int64)
        for t in lam:
            y=hull((U+t*Z).min(axis=0).tolist())
            a=np.maximum(a,np.array(T(y,S))-(t//2)*z)
        return hull(a.tolist())
    if c in 'AZEIB':
        if c=='A':f=mark(build(g),1)
        else:f=price(g,dict(zip('ZEIB','DLRJ'))[c])
        return hull(T(f,bigmat))
    raise ValueError(c)
def test(g,hp):
    @lru_cache(None)
    def go(word):
        return g if not word else price(go(word[:-1]),word[-1])
    def variants(word):
        yield word
        if 'CP' in word:yield from variants(word.replace('CP','s'))
        for c,b in zip('CDLRJ','AZEIB'):
            if c+'H' in word:yield word.replace(c+'H',b)
    vals=[]
    for seq in 'QQC dQC DC LQ lQQ ldQ lD dL R rQ J jQ'.split():
        for v in sorted(set(permutations(seq+hp))):
            if 'Q' in v and any(c in v and v.index(c)>v.index('Q') for c in 'dljr'):continue
            if 'l' in v and any(c in v and v.index(c)<v.index('l') for c in 'dD'):continue
            if 'd' in v and 'L' in v and v.index('d')>v.index('L'):continue
            for w in variants(''.join(v)):
                vals.append((C-go(w)[1],w))
    print(hp,len(vals),max(vals),flush=True)
test(small5,'HP');test(big5,'P');test(p5tail,'H')
U5=bv(a[::2],5)
F5=mark(U5,2); PP5=pair(U5)
J5=join(a,U5)
W5=lower(opQ(pair(J5)),improved(a,J5),weak(J5),full(J5.diagonal()))
one("PP5",PP5,1);one("U5",F5,1);one("U5h",hull(T(F5,bigmat)),0)
one("J5",W5,1);one("J5h",hull(T(W5,bigmat)),0)
one("J5r",pair(J5),1)
