"""Exact finite checks for the Fourier / cumulant identities in 514--522.
No estimates, no floating point. Coefficients in a prime field with Qth roots.
Uses the residue process on one side and a symmetric frequency enumeration on the other.
"""
import math, itertools, time
from functools import lru_cache
from sympy import nextprime, isprime, primitive_root

def modfield(n,h):
    k=h//n+1
    while not isprime(1+k*n):k+=1
    p=1+k*n
    return p,pow(int(primitive_root(p)),k,p)
def checks(ps,degree,anchors,sites,lower):
    Q=math.prod(ps)
    p,xi=modfield(Q,lower)
    def inv(x):return pow(int(x),-1,p)
    def prod(a):return math.prod(a)%p
    def exp(x):return pow(xi,x%Q,p)
    def mult(a,b):
        return [sum(a[j]*b[t-j] for j in range(t+1))%p for t in range(degree+1)]
    def div(a,b):
        assert b[0]==1
        v=[]
        for t in range(degree+1):
            v.append((a[t]-sum(v[j]*b[t-j] for j in range(t)))%p)
        return v
    def allow(x):return math.gcd(x,Q)==1
    A=[b for b in range(Q) if all(allow(i-b) for i in anchors)]
    assert A and not set(anchors).intersection(i for i,a in sites)
    assert len(sites)==len({i for i,a in sites})
    V=prod((l-1)*inv(l) for l in ps)
    def mass(B):
        v=[0]*(degree+1)
        for b in B:
            poly=[1]+[0]*degree
            for i,a in sites:
                if allow(i-b):
                    for d in range(degree,0,-1):
                        poly[d]=(poly[d]+poly[d-1]*a*inv(V))%p
            v=[(a+b)%p for a,b in zip(v,poly)]
        return [v0*inv(len(B))%p for v0 in v]
    Z=mass(range(Q))
    ZA=mass(A)
    ratio=div(ZA,Z)
    der=div([j*v%p for j,v in enumerate(Z)],Z)
    logZ=[0]+[der[j]*inv(j)%p for j in range(1,degree+1)]
    # Frequency sum. Precombine the blocks of equal positions with
    # signed coefficients of the ordinary logarithm, carrying the V factor.
    L={}
    H={}
    for beta in range(Q):
        f=prod(-inv(l-1) for l in ps if beta%l)
        assert f==sum(exp(-beta*i) for i in range(Q) if allow(i))*inv(Q)*inv(V)%p
        L[beta]=[0]+[sum(pow(a,d,p)*exp(i*beta) for i,a in sites)*
                              f*(-1)**(d-1)*pow(inv(V),d-1,p)*inv(d)%p for d in range(1,degree+1)]
        H[beta]=sum(exp(beta*i) for i in A)*inv(len(A))%p
    @lru_cache(None)
    def joint(m):
        # integer connected coefficient, condition on the block containing index zero
        if sum(m)%Q:return 0
        if len(m)==1:return 1
        if 0 in m:return 0
        val=1
        for size in range(len(m)-1):
            for tail in itertools.combinations(m[1:],size):
                if (m[0]+sum(tail))%Q==0:
                    val-=joint((m[0],)+tail)
        return val
    k=[0]*(degree+1)
    r=[1]+[0]*degree
    used=[0,0,0]
    for size in range(1,degree+1):
        base=0 if size==1 else 1
        for beta in itertools.combinations_with_replacement(range(base,Q),size):
            used[0]+=1
            b=-sum(beta)%Q
            if not b:
                mode=0
                c=joint(beta)
            else:
                mode=1
                c=joint(tuple(sorted((b,)+beta)))*H[b]%p
            if not c:continue
            used[1+mode]+=1
            coef=c*inv(math.prod(math.factorial(len(list(v))) for _,v in itertools.groupby(beta)))%p
            a=L[beta[0]]
            for z in beta[1:]:a=mult(a,L[z])
            out=r if mode else k
            for j in range(size,degree+1):out[j]=(out[j]+coef*a[j])%p
    assert k==logZ,(ps,k,logZ)
    assert r==ratio,(ps,r,ratio)
    print('Q',Q,'degree',degree,'anchors',anchors,'p',p,'terms',*used,'OK',flush=True)
def main():
    t=time.perf_counter()
    for lower in [10**7,10**9]:
        for ps,d in [([2,3],9),([2,5],7),([3,5],6),([2,3,5],4)]:
            for anchors in [(),(0,),(0,6,12)]:
                sites=[(i,((i+5)**3%17-8)) for i in range(-8,23) if i not in anchors]
                checks(ps,d,anchors,sites,lower)
    print('elapsed',time.perf_counter()-t)
if __name__=='__main__': main()
