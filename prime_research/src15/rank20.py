"""Exact, scaled checks of (1768)-(1769) and (1791) alongside (1706).
This code tests the math in a dense implementation. It does NOT attain (1789).
Ranks and nth are computed first, then checked with primecount by batch20.py.
Requires src, src14, lab/site on PYTHONPATH, and the two libraries of V19.
"""
from math import isqrt
import rank19 as v
from rank19 import ints,q,F,logs,signed
import numpy as np
assert __debug__

def hist(k,terms):
    t=list(terms)
    out=[0]*(max((k[d] for d,w in t),default=0)+1)
    for d,w in t: out[k[d]]+=w
    return F(out,q)
def readat(a,xs):
    # Cumulative sum modulo q. Negative arguments give zero.
    xs=list(xs)
    ans=[0]*len(xs);j=0;z=0
    for i,x in sorted(enumerate(xs),key=lambda p:p[1]):
        x=min(x,len(a)-1)
        while j<=x:
            z=(z+int(a[j]))%q;j+=1
        ans[i]=z
    return ans
def short(a,b,n):
    return a.mul_low(b,n)
def prefix(a):
    # This path is used exclusively for small integer (coarse or T) results.
    # Never accumulate 61-bit modular residues in int64.
    return np.cumsum(np.fromiter((signed(x) for x in a),dtype=np.int64),dtype=np.int64)
def at(pref,k): return int(pref[min(k,len(pref)-1)]) if len(pref) and k>=0 else 0

class Rank20:
    nth=v.Rank.nth
    def __init__(self,L):
        self.L=L;X=1<<L
        P=self.P=isqrt(X);D=4*P
        M=self.M=(P//4,P//2,P)
        H=self.H=(P//2,isqrt(P))
        a=isqrt(isqrt(P**3))
        b=isqrt(isqrt(isqrt(P**7)))
        self.cuts=cuts=[a,b,P//2,P,D]
        assert all(x<y for x,y in zip(cuts,cuts[1:]))
        pr,lp,mu=v.general_sieve(P)
        self.pr=pr;self.ps=ints(pr)
        self.ds=ds=[(k,mu[k]) for k in range(1,D+1) if mu[k] and lp[k]<=P]
        K=[];ks=[]
        for m in M:
            k=logs(pr,m);ks+=k
            z=[0]*(D+1)
            for p,x in zip(pr,k): z[p]=x
            for j in range(2,D+1):
                if lp[j]<=P:z[j]=z[lp[j]]+z[j//lp[j]]
            K.append(z)
        self.ks=ints(ks);N=M[0]*L+1;k=K[0];self.calls=[]
        assert (a+1)**(3*(M[0]-1))>1<<(N-1)
        assert (D+1)**(2*(M[0]-1))>1<<(N-1)
        # log Euler product minus log F_1, then the telescoping bands
        p=[0]*N
        for d in pr:
            r=k[d]
            for t in range(r,N,r): p[t]-=r
        main=F(p,q)
        self.bands=[]
        for j,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
            f=hist(k,((d,w) for d,w in ds if d<=lo))
            A=hist(k,((d,1) for d in range(1,lo+1)))
            G=hist(k,((d,w) for d,w in ds if lo<d<=hi))
            E=1-short(f,A,N)
            E2=short(E,E,N)
            assert not short(E2,E,N)
            I=short(A,1+E+E2,N)
            assert short(f,I,N)==1
            if j==0:
                df=f.derivative().left_shift(1)
                # Keep the deliberate failure of I=A(1+E) for a counterexample.
                miss=short(df,short(A,E2,N),N)
                wrong=miss.right_shift(1).integral()
                self.wrong=wrong
                main=main-short(df,I,N)
                main=main.right_shift(1).integral()
            quad=short(short(G,G,N),short(A,A,N),N)
            linear=short(G,I,N)
            term=linear-quad*((q+1)//2)
            # Separate, algebraically independent check via the log derivative.
            B=f+G
            test=B.derivative().mul_low(B.inverse_series_trunc(N),N-1)
            test-=f.derivative().mul_low(f.inverse_series_trunc(N),N-1)
            assert term==test.integral()
            # Necessity of the quadratic term is easily falsifiable.
            self.bands.append(dict(lo=lo,hi=hi,mu_support=sum(1 for d,w in ds if lo<d<=hi),
                      nonzero=sum(bool(c) for c in G),quad_support=sum(bool(c) for c in quad)))
            main-=term
        # Every coefficient of the difference is an integer by W^2=0.
        self.main=prefix(main)
        self.max_step=max(abs(signed(x)) for x in main)
        assert self.max_step<2**39
        # Cross-check (1768) via full truncated Euler series (no log differences).
        # exp(log Euler) is built in V19, and all coefficients are compared.
        old=F(v.fps(ks[:len(pr)],N),q)
        orig=old-hist(k,ds)
        assert short(orig,old.inverse_series_trunc(N),N)==main
        del old,orig,main
        self.poly=[];self.component_counts=[]
        for i in range(2):
            t=[1]*(D+1)
            for j in range(2,D+1):
                p=lp[j]; t[j]=t[j//p]*(p if p<=v.R[i] else 1)
            U=[(d,w) for d,w in ds if (d//t[d])*H[i]>D]
            V=[(j,1) for j in range(1,P+1) if t[j]==1]
            W=[(j,1) for j in range(1,H[i]+1) if j==t[j]]
            for j in (i,i+1):
                k=K[j]; lim=M[j]*L+1
                def mul(x,y):return short(x,y,lim)
                def part(l,r,data):return hist(k,((u,w) for u,w in data if l<u<=r))
                C=hist(k,W)
                direct=mul(mul(hist(k,U),hist(k,V)),C)
                each=mul(part(0,a,U),part(0,a,V)); cnt=1
                for lo,hi in zip(cuts,cuts[1:]):
                    each+=mul(part(lo,hi,U),part(0,hi,V))
                    each+=mul(part(0,lo,U),part(lo,hi,V));cnt+=2
                each=mul(each,C)
                assert direct==each
                # Enough headroom: |U| |V| |W| < 4P^3.
                assert 4*P**3<q//2
                self.poly.append(prefix(-each));self.component_counts.append(cnt)
    def rank(self,y):
        P,L=self.P,self.L
        assert 1<<(L-3)<=y<=1<<L
        Y=[logs([y],m)[0] for m in self.M]
        small=sum(w*(y//d) for d,w in self.ds)
        rest=at(self.main,Y[0])
        coarse=len(self.pr)-1+small+rest
        T=[at(A,Y[j]) for A,j in zip(self.poly,(0,1,1,2))]
        shifts=[T[i+1]-T[i] for i in (0,2)]
        res=(v.L64*20)()
        err=v.lib.corrections(y,L,P,self.ps,len(self.pr),self.ks,ints(self.M),
                        ints(Y),ints(v.R),ints(self.H),res)
        if err:raise ValueError(err,y,L)
        r=list(res)
        assert r[10:12]==shifts
        fine=coarse+sum(shifts)+sum(r[4:7])
        assert fine==coarse+r[3] and 0<=fine<y
        self.calls.append(dict(y=y,Y=Y,small=small,rest=rest,coarse=coarse,
                          T=T,dT=shifts,correction=r,pi=fine))
        return fine
    def counter(self):
        d=readat(self.wrong,(row['Y'][0] for row in self.calls))
        for row,err in zip(self.calls,d):row['omit_E_squared_mod_q']=err
        return sum(bool(x) for x in d)
