"""Finite schedules. The inputs are b,d and the small sieve bound, no labels."""
from math import log2,prod
from core import primes_le
import numpy as np
from functools import lru_cache

def moduli(b):
    qs=[]
    D=1
    for q in primes_le(3*b):
        D*=q
        qs.append(q)
        if D>=1<<b:
            return qs
    raise ValueError(b)

def factors(p,d):
    return [((p-1-j)/(p-2-j)) for _ in range(d) for j in range(p-2)]+[3]*(d-1)

def distribute(b,d,z,alpha):
    ps=moduli(b)
    n=d*(ps[-1]-1)-1
    small=[p for p in ps if p<=z]
    slots={p:tuple(range(d*(p-1)-1)) for p in small}
    load=np.full(n,log2(prod(small)))
    cost=np.ones(n)
    for p in small:
        a=factors(p,d)
        cost[:len(a)]*=a
    for p in ps[::-1]:
        if p<=z: continue
        a=factors(p,d)
        k=len(a)
        # monotone assignment: assign the j-th operation to slot j+r_j with r_j nondecreasing.
        if k==n:
            ts=np.arange(n)
        else:
            m=n-k+1
            row=np.zeros(m)
            back=np.empty((k,m))
            inc=alpha*(log2(p)*load)
            for j,h in enumerate(a):
                v=inc[j:j+m]+(h-1)*cost[j:j+m]+row
                back[j]=v
                row=np.minimum.accumulate(v)
            amax=m
            rev=[]
            for j in reversed(range(k)):
                r=int(np.argmin(back[j,:amax]))
                amax=r+1
                rev.append(j+r)
            ts=np.array(rev[::-1])
        cost[ts]*=a
        load[ts]+=log2(p)
        slots[p]=tuple(map(int,ts))
    return slots,float(load.max()),float(np.mean(cost)),float(np.max(cost))

@lru_cache(maxsize=64)
def schedule(b,d,z,logB):
    T=(1<<b)//((4*d)<<logB)
    bound=log2(T)-1
    cases=[distribute(b,d,z,a) for a in (0.002,0.01,0.04,0.12,0.3,1,3,9)]
    slots,peak,mean,high=min(cases,key=lambda x:10000*max(x[1]-bound,0)+x[2]+x[3]/10+x[1]/1000)
    assert peak<log2(T),(b,d,peak,log2(T))
    ps=moduli(b)
    n=d*(ps[-1]-1)-1
    steps=[[] for _ in range(n)]
    for p in ps:
        assert len(slots[p])==d*(p-1)-1 and tuple(sorted(set(slots[p])))==slots[p]
        for i in slots[p]:
            steps[i].append(p)
    return steps,dict(peak=peak,mean=mean,high=high,slack=log2(T)-peak)
