"""Artificial world where small-prime clocks start at independent phases.
Generate no prime positions. Test transfer of binary threshold statistics."""
from plan import *
from core import *
from masks import threshold, describe
from math import exp
import numpy as np

def pulse_world(N):
    """One-sided, self-starting world. Every unmarked t creates a clock that
    first rings at t*t, then every t steps. Return births and collision counts."""
    events={}
    births=[]
    intensity=[0]*(N+1)
    for t in range(2,N+1):
        clocks=events.pop(t,())
        intensity[t]=len(clocks)
        if not clocks:
            births.append(t)
            if t*t<=N: events.setdefault(t*t,[]).append(t)
        for p in clocks:
            if t+p<=N: events.setdefault(t+p,[]).append(p)
    return births,intensity

def phase_mask(H,P,phases):
    out=bytearray(b'\1')*H
    for p,a in zip(P,phases,strict=True):
        j=(int(a)-1)%p
        if j<H: out[j::p]=bytes(1+(H-1-j)//p)
    return out

def artificial(par,n,stage):
    b=par['b']
    X=1<<b
    H,z=par['maskH'],par['z']
    P=primes_le(z)
    P_arr=np.array(P,dtype=np.int64)
    rg=randgen(stage,'phases',b)
    rng=np.random.Generator(np.random.PCG64(rg.getrandbits(128)))
    for _ in range(n):
        shifts=rng.integers(0,P_arr,dtype=np.int64)
        raw=phase_mask(H,P,shifts)
        S=[j for j,v in enumerate(raw,1) if v]
        t=threshold(S,z,X,par['L'])
        if not t: yield None
        else:
            k,h,C=t
            y=first_in(C.value,C.modulus,X)
            in_range=y<2*X
            coherent=in_range and all(y%p==a for p,a in zip(P,shifts))
            used=dict(C.used)
            if any(a!=int(shifts[i]) for i,p in enumerate(P) if (a:=used.get(p)) is not None):
                raise ArithmeticError("lost a phase")
            yield [k,h,in_range,bool(coherent)]

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,'phases',b)
    j=Journal(folder)
    par=params(b)
    emit(folder/'pred.gz',artificial(par,n,stage))
    j.step('world',['pred.gz'])
    A=list(load_rows(folder/'pred.gz'))
    feats=[a for a in A if a]
    L,ell=par['L'],par['ell']
    times=[a[1] for a in feats]
    result=dict(n=n,params=par,measured=len(feats),H=describe(times),
                H_norm=describe(h/(L*ell**2) for h in times),
                interval_possible=sum(a[2] for a in feats),
                phases_real=sum(a[3] for a in feats),
                iid_H=L*(ell+0.5772156649015329)/par['V'])
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'phases',b,n,len(feats),round(result['H_norm']['median'],3),
          result['interval_possible'],result['phases_real'],flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'phases'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
