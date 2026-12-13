"""Forecast in the two ensembles of 38-40, then certify actual first returns.
The predictor sees h and sieve primes through 4093, never a label at h_i+t.
The native wheel only finds candidates for independent verification.
"""
import ctypes, math, sys, time
import numpy as np
from functools import lru_cache
from pathlib import Path
import gmpy2
from flint import fmpz
from plan import ROOT, randgen
from core import primes_le

CUTS=(1,2,3,5,7,13,31,97,251,1021,4093)
CERT=2053
PS=primes_le(max(CUTS))
def ok(n):
    return bool(gmpy2.is_probab_prime(n,1) and fmpz(n).is_prime())
def draw(rng,b,k,model,screen=None):
    X=1<<b
    if model=='A':
        # Uniform iid integers conditioned on admissibility and distinctness.
        # Force parity together, since this part of the conditioning is exact.
        trials=0
        while True:
            trials+=1
            a=rng.randrange(2)
            h=[2*X+2*rng.randrange(X//2)+a for _ in range(k)]
            if len(set(h))==k and all(len({x%p for x in h})<p for p in primes_le(k)[1:]):
                return h,trials
    if model=='P':
        h=[]
        trials=0
        while len(h)<k:
            trials+=1
            x=2*X+2*rng.randrange(X//2)+1
            if screen is not None: screen.append(x)
            if x not in h and ok(x): h.append(x)
        return h,trials
    raise ValueError(model)
def forecast(b,h):
    # The same continuous-scale forecast with and without the finite log change.
    k=len(h)
    local=math.prod(math.log(x) for x in h)
    L=b*math.log(2)
    extra=0.
    H={'z1':local}
    for p in PS:
        occ=len({x%p for x in h})
        if occ==p: raise ValueError('inadmissible')
        extra += k*math.log1p(-1/p)-math.log1p(-occ/p)
        if p in CUTS: H['z'+str(p)]=local*math.exp(extra)
    H['asymptotic']=L**k*math.exp(extra)
    return H
def cohort(stage,b,k,n,model,screen=None):
    rng=randgen(stage,'returns-v7-'+model,b,stream=k)
    rows=[]
    for _ in range(n):
        s=time.perf_counter_ns()
        h,trials=draw(rng,b,k,model,screen)
        t=time.perf_counter_ns()
        H=forecast(b,h)
        rows.append(dict(h=h,trials=trials,H=H,draw_ns=t-s,forecast_ns=time.perf_counter_ns()-t))
    D=max(1,round(math.exp(math.fsum(math.log(row['H']['z4093']) for row in rows)/n)))
    for row in rows:
        row['D']=D
        row['end']=max(D,int(4*row['H']['z4093']))
        row['p']={key:-math.expm1(-D/x) for key,x in row['H'].items()}
    return rows
@lru_cache(maxsize=1)
def native():
    lib=ctypes.CDLL(str(ROOT/('lab/wheel7.dll' if sys.platform=='win32' else 'lab/wheel7.so')))
    op=lib.wheel7
    I,U,V=ctypes.c_uint32,ctypes.c_uint64,ctypes.c_void_p
    op.argtypes=[U,I,V,I,V,V,U]
    op.restype=U
    return op
def candidates(h,end,z=CERT,cap=None):
    ps=primes_le(z)
    k=len(h)
    if z>=min(h) or not 0<=end<1<<63 or z>=65536 or k>256:raise ValueError
    forbidden=[tuple({-x%p for x in h}) for p in ps]
    if not ps: return np.arange(1,end+1,dtype=np.uint64)
    vals=np.array([[(-x)%p for x in h] for p in ps],dtype=np.uint32)
    sp=np.array(ps,dtype=np.uint32)
    cap=max(128,int(1.1*end*math.prod(1-len(r)/p for p,r in zip(ps,forbidden)))+128) if cap is None else cap
    while True:
        if cap>=1<<28: raise OverflowError('verification chunk too large')
        out=np.empty(cap,dtype=np.uint64)
        n=native()(end,len(ps),sp.ctypes.data,k,vals.ctypes.data,out.ctypes.data,cap)
        if n<=cap: return out[:n]
        cap=n
def check_row(row,z=CERT):
    h=row['h']
    start=time.process_time_ns()
    c=candidates(h,row['end'],z=z)
    mid=time.process_time_ns()
    n=0
    hits=[]
    for t in c.tolist():
        for x in h:
            n+=1
            if not gmpy2.is_probab_prime(x+t,1): break
        else:
            # GMP can rule out a composite before all k hits. Every accepted
            # prime (including those in sample P) requires an actual FLINT proof.
            if all(fmpz(x+t).is_prime() for x in h): hits.append(t)
    end=time.process_time_ns()
    return dict(hits=sorted(hits),candidates=len(c),gmp=n,wheel_ns=mid-start,verify_ns=end-mid)
