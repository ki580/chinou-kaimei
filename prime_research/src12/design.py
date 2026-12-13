"""Search for a certificate, with floating-point estimates. No numerical
value here is used for proof. Always run occupancy.py on the output.
"""
import argparse
from math import comb, factorial, prod, log
from functools import lru_cache
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, vstack
from scipy.optimize import linprog
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid

from occupancy import choices, parts, aut, SCALE

def sieve():
    x=np.linspace(0,15,30001)
    s=np.zeros((2,len(x)))
    s[0,:]=2
    for _ in range(15):
        s[1,4000:]=.0005*cumulative_trapezoid(s[0,2000:-2000]/x[2000:-2000],initial=0)
        s[0,4000:]=2+.0005*cumulative_trapezoid(s[1,2000:-2000]/x[2000:-2000],initial=0)
    return CubicSpline(x,s.T)

def patterns(n,y):
    yield (n,)
    for l in range(1,n//y):
        for a in parts(n-l,y):
            if len(a)>l:
                yield a

def rough_density(n,p):
    k=len(p)
    if k==1:
        return 1
    l=n-sum(p)
    x=l/k
    dev=sum(1/(j+x)**2 for j in p)
    vol=sum((-1)**j * comb(k,j) * (l-j)**(k-1) for j in range(l))/factorial(k-1)
    return vol*n/prod((j+x)**b *factorial(b) for j,b in Counter(p).items())*(1+.075*dev)

def estimate_cost(n,y,ap,d=.625):
    ss=sieve()
    x,w=np.polynomial.legendre.leggauss(4)
    x=(x+1)/2
    w=w/2
    @lru_cache(None)
    def grid(k,t):
        z=np.arange(4**k)
        v=np.array([x[(z//4**i)%4] for i in range(k)])
        u=(d*n-t-v.sum(axis=0))/y
        wt=np.asarray([w[(z//4**i)%4] for i in range(k)]).prod(axis=0)
        return np.atleast_1d(wt)[:,None]*ss(u)/np.asarray(u).reshape(-1,1)*n/y,v
    def calc(a):
        if not a:
            return ss(d*n/y)/(d*n/y)*n/y
        if len(a)>6:
            s=(d*n-sum(a)-len(a)/2)/y
            return prod(log(1+1/j) for j in a)*ss(s)/s*n/y/aut(a)
        base,v=grid(len(a),sum(a))
        return (base/np.prod(np.asarray(a)[:,None]+v,axis=0)[:,None]).sum(axis=0)/aut(a)
    return np.array([calc(a) for a in ap]).T

def search(n,y,cap):
    p=list(patterns(n,y))
    mu=np.array([rough_density(n,a) for a in p])
    rows,cols,data=[],[],[]
    index={}
    for j,t in enumerate(p):
        for a,w in choices(t):
            if sum(a)+len(a)>=n*.5 or sum(a)+len(a)+y>=n*.625:
                continue
            i=index.setdefault(a,len(index))
            rows.append(i)
            cols.append(j)
            data.append(w)
    nrow=len(index)
    A=csr_matrix((data,(rows,cols)),shape=(nrow,len(p)))
    upper,lower=estimate_cost(n,y,index)
    c=np.zeros(len(p))
    c[0]=-1
    bounds=[(0,cap*v) for v in mu]
    bounds[0]=(0,None)
    print('starting',n,y,len(p),nrow,flush=True)
    res=linprog(c,A_ub=vstack((A,-A)),b_ub=np.r_[upper,-lower],
                bounds=bounds,method='highs-ds')
    if not res.success:
        raise ValueError(res.message)
    coeff=-res.ineqlin.marginals[:nrow]+res.ineqlin.marginals[nrow:]
    neg=-np.minimum(A.T@coeff,0)@mu
    print('numerical estimate',-res.fun,'negative part',neg,
          'ratio',(1-neg)/(-res.fun-cap*neg))
    return {a:round(v*SCALE) for a,v in zip(index,coeff) if abs(v)>1e-6}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=55)
    ap.add_argument('--y',type=int,default=4)
    ap.add_argument('--cap',type=float,default=3.08)
    ap.add_argument('--out',default='checks/trial.txt')
    ar=ap.parse_args()
    terms=search(ar.n,ar.y,ar.cap)
    with Path(ar.out).open('w',encoding='ascii') as f:
        for a,w in sorted(terms.items()):
            print(w,*a,file=f)
    print('wrote',len(terms),'terms to',ar.out)
