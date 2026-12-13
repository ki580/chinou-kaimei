"""Poisson projection for bands of divisors. Float discovery, integer certificate.
With --build: write the integer witnesses. Defaults to verification only.
"""
from pathlib import Path
from functools import lru_cache
from math import log
from collections import defaultdict
from multiplier import S, log_ratio
from wide import certificate
import json, sys, os
os.environ["OPENBLAS_NUM_THREADS"]="1"
D=Path(__file__).resolve().parents[1]/"checks"
F=D/"witnesses"
def choices(m,c,d,n=0,t=0,k=1,a=()):
    if n>=m:
        yield a
    if d:
        for j in range(k,m):
            if t+j+1>c:break
            yield from choices(m,c,d-1,n+j,t+j+1,j,a+(j,))
def subs(a):
    if not a:
        yield (),()
        return
    k=a[0]; t=a.count(k)
    for x,y in subs(a[t:]):
        for i in range(t+1):
            yield (k,)*i+x,(k,)*(t-i)+y
def threshold(a,m):
    # all choices cover ratio >=2 by adding actual factors until threshold
    u=2*m
    for x,y in subs(a):
        if sum(x)>=m:u=min(u,sum(x)+len(x))
    return u
@lru_cache(None)
def mass(a):
    return 1. if not a else log(1+1/a[0])/a.count(a[0])*mass(a[1:])
def build(m,c,degree):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import lsqr
    import numpy as np
    A=list(choices(m,c,degree))
    A.sort(key=lambda a:threshold(a,m))
    index={():0}; r=[]; col=[]; e=[]
    for j,a in enumerate(A):
        s=mass(a)**.5
        for b,z in subs(a):
            r.append(index.setdefault(b,len(index)))
            col.append(j)
            e.append(mass(b)**.5*mass(z)/s)
    M=coo_matrix((e,(r,col)),shape=(len(index),len(A))).tocsc()
    v=np.zeros(len(index));v[0]=1
    print(m,c,degree,len(A),len(index),len(e),flush=True)
    for u in range(m+2,2*m+1):
        k=sum(1 for a in A if threshold(a,m)<=u)
        if not k:continue
        B=M[:,:k].tocsr()
        sol=lsqr(B,v,atol=1e-10,btol=1e-10,iter_lim=150)
        x=sol[0]
        res=B@x
        print(m,u,k,sol[2],res[0]**2/(res[1:]@res[1:]),flush=True)
        W={a:round(y*10**10/mass(a)**.5) for a,y in zip(A,x)}
        F.mkdir(exist_ok=True)
        (F/f'{m}_{u}_{c}_{degree}.txt').write_text(''.join(
            ' '.join(map(str,(*a,w)))+'\n' for a,w in sorted(W.items()) if w))
@lru_cache(None)
def bounds(a):
    if not a:return S,S
    j=a[0]
    l,h=bounds(a[1:])
    b=log_ratio(j+1,j)
    d=S*a.count(j)
    return l*b//d, (h*(b+1000)+d-1)//d
def verify(path):
    m,u,c,degree=map(int,path.stem.split('_'))
    assert m+1<=u<=2*m
    lo=defaultdict(int); hi=defaultdict(int)
    for line in path.read_text().splitlines():
        *a,w=map(int,line.split())
        a=tuple(a)
        assert 0<len(a)<=degree and 1<=a[0] and a[-1]<m and a==tuple(sorted(a))
        assert sum(a)>=m and sum(a)+len(a)<=c
        assert threshold(a,m)<=u
        for b,z in subs(a):
            l,h=bounds(z)
            lo[b]+=w*(l if w>0 else h)
            hi[b]+=w*(h if w>0 else l)
    mu=lo[()]
    var=sum(bounds(b)[1]*max(lo[b]**2,hi[b]**2) for b in lo if b)
    assert mu>0 and var>0
    return dict(m=m,u=u,c=c,d=degree,mu_min=mu,var_max=var,eta_S=mu**2*S**2//var)
def certify(v,s=19,n=50000):
    def add(i,h,a,b):
        eta=0
        for row in v:
            m=row['m'];c=row['c'];u=row['u']
            if (a*u<b*m and 5*b*m+c*a<5*h*m and
                       4*b*m+2*c*a<5*h*m):
                eta=max(eta,row['eta_S'])
        return eta,S
    return certificate(2*(s+2)*n,n,s,add=add)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--build':
        build(*map(int,sys.argv[2:]))
    else:
        v=[verify(p) for p in sorted(F.glob("*.txt"))]
        print([(row['u'],row['eta_S']/S) for row in v])
        results=[certify(v,s) for s in (19,17)]
        print(results)
        (D/'composite.json').write_text(json.dumps(dict(witnesses=v,bands=results),indent=1)+'\n')
