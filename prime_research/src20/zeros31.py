"""All anchored singular series coefficients for small diameters, with Arb enclosures.
Usage: python src20/zeros31.py 24
Scale integers by 2. For each p >= 3 sum exactly over the forbidden residue;
a surviving position has weight 1/V. All factors above P are universal at fixed order.
"""
from sympy import primerange, mobius
from collections import defaultdict
from functools import lru_cache
from math import prod,comb
import flint as f
import sys,time
f.ctx.prec=640
P=127
K=80
ps=list(primerange(P+1))
R=f.arb
@lru_cache(None)
def pre():
    t={l:R(l).zeta().log()+sum((1-R(p)**(-l)).log() for p in ps) for l in range(2,K+1)}
    return {k:sum(t[k*i]*int(mobius(i))/i for i in range(1,K//k+1)) for k in range(2,K+1)}
@lru_cache(None)
def tail(r):
    assert 2<=r<=40
    v=sum(pre()[k]*(r-r**k)/k for k in range(2,K+1))
    # At kd=m>K the absolute log coefficient is <= r^m, and
    # sum_{p>P} p^-m <= P^(1-m)/(m-1). No prime-density bound is used.
    eta=R(r)/P
    err=P*eta**(K+1)/(1-eta)
    return (v+R(0,err.upper())).exp()
def survivors(k):
    assert 1<=k<40
    A={(1<<(k-1))-1:1}
    norm=1
    for p in ps[1:]:
        if p>k: break
        blocked=[t for t in range(p) if t not in [0,k%p]]
        shifts=[sum(1<<(i-1) for i in range(t,k,p)) for t in blocked]
        B=defaultdict(int)
        for mask,n in A.items():
            for D in shifts:B[mask&~D]+=n
        norm*=len(shifts)
        A=B
    assert sum(A.values())==norm
    deg=max(t.bit_count() for t in A)
    counts=[sum(n*comb(t.bit_count(),r) for t,n in A.items()) for r in range(deg+1)]
    return counts,len(A)
def coef(k):
    counts,n=survivors(k)
    V=prod(1-1/R(p) for p in ps)
    v=[R(1)]
    for j in range(1,len(counts)):
        z=R(counts[j])/counts[0]
        z*=prod((R(p)-j-2)/(p-2) for p in ps[1:] if p>k)
        if z.is_zero():break
        v.append(z*V**(-j)*tail(j+2)/tail(2))
    assert all(c>0 for c in v)
    return v,n
def roots(k):
    c,n=coef(k)
    r=f.acb_poly(list(reversed(c))).roots(1e-22) if len(c)>1 else []
    assert len(r)==len(c)-1
    assert all(t.real<0 for t in r)
    # Each ball isolates one root. An enclosure meeting the real axis also has to
    # be disjoint from the conjugate of every other ball in order to infer reality.
    for i,t in enumerate(r):
        if 0 in t.imag:assert all(i==j or not t.overlaps(u.conjugate()) for j,u in enumerate(r))
    return c,n,r
def main(n):
    from law30 import load
    M,_=load()
    err=0.
    nonreal=[]
    start=time.perf_counter()
    for k in range(1,n+1):
        c,t,r=roots(k)
        for j,a in enumerate(c[:len(M)]):
            b=float(a)*prod(range(1,j+1))
            err=max(err,abs(b-M[j][k-1])/(1+b))
        z=[u for u in r if u.imag>0]
        if z:nonreal.append(k*2)
        print(k*2,'masks',t,'degree',len(r),'upper',len(z),flush=True)
        if k in (16,18):
            print('coefs',[x.str(16) for x in c])
            print('inverse roots',*[x.str(16) for x in r],flush=True)
    print('nonreal',nonreal,'error',err,'time',time.perf_counter()-start,flush=True)
    assert err<1e-12
if __name__=='__main__':main(int(sys.argv[1]))
