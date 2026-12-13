"""Small-scale exact check of (1687), (1688), (1690), (1706).
Use integer floor(log2(n)*m) with outward-rounded MPFR and integer fallback.
FLINT 0.9.0 / GMPY2 2.3.2. C++ segments are only for finite checks.
"""
from ctypes import CDLL, c_int, c_int64, POINTER
from math import isqrt
from itertools import accumulate
from pathlib import Path
from flint import fmpz_poly as Z, nmod_poly as F
from gmpy2 import context, RoundUp, RoundDown, exp2, log2, mpfr, mpz, iroot
import bisect, os
ROOT=Path(__file__).resolve().parents[1]
lib=CDLL(str(ROOT/'lab'/('boundary19.dll' if os.name=='nt' else 'boundary19.so')))
L64=c_int64
ip=POINTER(c_int)
lib.corrections.argtypes=[L64,c_int,c_int,ip,c_int,ip,ip,ip,ip,ip,POINTER(L64)]
lib.corrections.restype=c_int
q=(1<<61)-1
R=(17,5)
def ints(a): return (c_int*len(a))(*a)
def hist(keys,Y=None,weights=None):
    n=max(keys)+1 if Y is None else Y+1
    h=[0]*n
    if weights is None:
        for k in keys:
            if k<n: h[k]+=1
    else:
        for k,w in zip(keys,weights):
            if k<n: h[k]+=w
    return h
def signed(x):
    z=int(x)
    return z-q if 2*z>q else z
def fps(k,N):
    D=[0]*N
    inv=[0]+[pow(j,-1,q) for j in range(1,N//min(k)+2)]
    for t in k:
        for j,u in enumerate(range(t,N,t),1):
            D[u]=(D[u]-inv[j])%q
    d=F(D,q)
    a=F([1],q)
    s=1
    while s<N:
        s=min(2*s,N)
        loga=a.derivative().mul_low(a.inverse_series_trunc(s),s-1).integral()
        a=a.mul_low(1+d.truncate(s)-loga,s)
    return [signed(z) for z in a.coeffs()]
def logs(U,m):
    def floors(rd):
        with context(precision=96,round=rd):
            return [int(log2(mpfr(u))*m) for u in U]
    a,b=floors(RoundDown),floors(RoundUp)
    return [x if x==y else (mpz(u)**m).bit_length()-1 for x,y,u in zip(a,b,U)]
def prefix_exact(m,N):
    def limits(rd):
        with context(precision=128,round=rd):
            return [int(exp2(mpfr(j)/m)*2**90) for j in range(m)]
    a,b=limits(RoundDown),limits(RoundUp)
    for j in range(1,N+1):
        u,t=divmod(j,m)
        if not t: yield (1<<u)-1
        else:
            l=a[t]>>(90-u); r=(b[t]+1)>>(90-u)
            yield l if l==r else int(iroot(mpz(1)<<j,m)[0])
def general_sieve(P):
    lp=[0]*(4*P+1)
    primes=[]
    for p in range(2,len(lp)):
        if lp[p]: continue
        if p<=P: primes.append(p)
        for k in range(p,len(lp),p): lp[k]=p
    mu=[0]*len(lp);mu[1]=1
    for k in range(2,len(lp)):
        p=lp[k];u=k//p
        if u%p: mu[k]=-mu[u]
    return primes,lp,mu
def cutoff(a,b): return a[min(len(a)-1,b)] if b>=0 else 0
class Rank:
    def __init__(self,L):
        self.L=L;X=1<<L
        self.P=P=isqrt(X);D=4*P
        # Finite pilot parameters, not the asymptotic schedules.
        M=self.M=(max(P//4,L+2),P//2,P)
        H=self.H=(P//2,isqrt(P))
        pr,lp,mu=general_sieve(P)
        self.pr=pr;self.ps=ints(pr)
        self.ds=[(k,mu[k]) for k in range(1,D+1) if mu[k] and lp[k]<=P]
        ks=[];K=[]
        for m in M:
            k=logs(pr,m)
            ks+=k
            v=[0]*(D+1)
            for p,t in zip(pr,k):v[p]=t
            for j in range(2,D+1):
                if lp[j]<=P:v[j]=v[lp[j]]+v[j//lp[j]]
            K.append(v)
        self.ks=ints(ks);self.K0=K[0]
        m=M[0];N=m*L+1
        self.euler=fps(ks[:len(pr)],N)
        hh=list(accumulate(hist(K[0][1:P+1],N-1)))
        self.pref=[r+max(0,z-P) for r,z in zip(hh,prefix_exact(m,N))]
        self.poly=[]
        for i in (0,1):
            R0=R[i];H0=H[i]
            t=[1]*(D+1)
            for j in range(2,D+1):
                p=lp[j];t[j]=t[j//p]*(p if p<=R0 else 1)
            U=[(d,w) for d,w in self.ds if (d//t[d])*H0>D]
            V=[j for j in range(1,P+1) if t[j]==1]
            W=[j for j in range(1,H0+1) if j==t[j]]
            for j in (i,i+1):
                k=K[j]
                def shifted(S):
                    keys=[k[s] for s,_ in S]
                    t0=min(keys)
                    return t0,Z(hist([e-t0 for e in keys],weights=[w for s,w in S]))
                s0,A=shifted(U);s1,B=shifted([(v,1) for v in V]);s2,C=shifted([(v,1) for v in W])
                self.poly.append((s0+s1+s2,list(accumulate(-int(u) for u in (A*B*C)))))
        self.calls=[]
    def rank(self,y):
        P,L=self.P,self.L
        assert 1<<(L-3)<=y<=1<<L
        Y=[logs([y],m)[0] for m in self.M]
        z=Y[0]
        a=sum(w*self.pref[z-k] for k,w in enumerate(self.euler[:z+1]) if w)
        b=sum(w*(y//u-cutoff(self.pref,z-self.K0[u])) for u,w in self.ds)
        coarse=len(self.pr)-1+a+b
        T=[cutoff(A,Y[j]-s) for (s,A),j in zip(self.poly,(0,1,1,2))]
        shifts=[T[i+1]-T[i] for i in (0,2)]
        res=(L64*20)()
        err=lib.corrections(y,L,P,self.ps,len(self.pr),self.ks,ints(self.M),ints(Y),ints(R),ints(self.H),res)
        if err: raise ValueError(err,y,L)
        r=list(res)
        assert r[10:12]==shifts,(r,shifts,T,y)
        fine=coarse+sum(shifts)+sum(r[4:7])
        assert fine==coarse+r[3]
        report=dict(y=y,coarse=coarse,T=T,dT=shifts,correction=r,pi=fine)
        self.calls.append(report)
        return fine
    def nth(self,n):
        # Bisection for this experiment rather than the expensive high-degree
        # smoothed rank of Chapter 333. Certified input bracket is rechecked.
        lo,hi=1<<(self.L-3),1<<self.L
        left=self.rank(lo)
        if not left<n<=self.rank(hi):raise ValueError(n)
        while hi-lo>2*self.P:
            y=(hi+lo)//2
            a=self.rank(y)
            if a>=n:hi=y
            else:lo,left=y,a
        b=bytearray([1])*(hi-lo)
        for p in self.pr:
            j=(-(lo+1))%p
            if j<len(b):b[j::p]=bytes(1+(len(b)-j-1)//p)
        return [lo+1+i for i,u in enumerate(b) if u][n-left-1]
