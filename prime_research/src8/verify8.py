"""Independent population sampling and exact labels for the clock experiment."""
from functools import lru_cache
from math import prod,gcd
import time
import gmpy2
from flint import fmpz
from plan import randgen
from core import primes_le

PRE=13
CUT=313
W=prod(primes_le(PRE))

def ok(n):
    # Probable-prime filter used solely to reject. FLINT proves every positive.
    return bool(gmpy2.is_probab_prime(n,1) and fmpz(n).is_prime())

def modulus(stage,bits,rep,factor):
    if factor==0: return 1,[]
    if factor not in (1,210):raise ValueError()
    rng=randgen(stage,'clock8-q-'+str(factor),bits,rep)
    Q=1<<bits
    while True:
        y=rng.randrange((Q+factor-1)//factor,(Q+(Q>>23))//factor)
        if ok(y): return y*factor,list(primes_le(7) if factor>1 else ())+[y]

@lru_cache(maxsize=96)
def wheel(q0,m,b,R):
    if W%m: raise ValueError()
    valid=[a for a in range(b,W,m)
          if all(gcd(a+h*q0,W)==1 for h in R) and gcd(a,gcd(W,q0))==1]
    if not valid:raise ValueError("empty population")
    return valid

def proposals(rng,u):
    q=u['q']
    valid=wheel(q%W,u['m'],u['b'],tuple(u['R']))
    lo,hi=u['lo'],u['hi']
    while True:
        x=rng.randrange(lo//W,(hi+W-1)//W)*W+rng.choice(valid)
        if lo<=x<hi and gcd(x,q)==1:yield x

def stream(stage,u,key):
    return proposals(randgen(stage,'clock8-sample-'+key,u['bits']),u)

def sample_chunk(args):
    stage,u,key,n=args
    gen=stream(stage,u,key)
    start=time.process_time()
    rows=[]
    tries=0
    while len(rows)<n:
        x=next(gen)
        tries+=1
        if all(gmpy2.is_probab_prime(x+h*u['q'],1) for h in u['R']):
            if all(fmpz(x+h*u['q']).is_prime() for h in u['R']):
                rows.append(x)
    return dict(key=key,tries=tries,rows=rows,cpu_s=time.process_time()-start)
def audit(stage,u,chunks):
    start=time.perf_counter()
    xs=[x for ch in chunks for x in ch['rows']]
    assert len(xs)==len(set(xs))
    assert all(u['lo']<=x<u['hi'] and gcd(x,u['q'])==1 and x%u['m']==u['b'] for x in xs)
    checked=0
    mode='disjoint strips'
    if u['q']==1:
        # Check target intervals (even for short rows use the longer horizon).
        # Also replay proposals, checking every possible screening test for overlaps.
        mode='disjoint strips and 104-bit prefix replay'
        last=u['last']+u['s']
        sx=sorted(xs)
        assert all(y-x>last for x,y in zip(sx,sx[1:]))
        shift=max(8,u['bits']-104)
        box={}
        for x in sx:
            for v in range((x+u['s']+1)>>shift,((x+last)>>shift)+1):
                box.setdefault(v,[]).append(x)
        if u['R']:
            for ch in chunks:
                gen=stream(stage,u,ch['key'])
                for i in range(ch['tries']):
                    x=next(gen)
                    for h in u['R']:
                        for y in box.get((x+h)>>shift,()):
                            if y+u['s']<x+h<=y+last: raise RuntimeError('screen in label window')
                        checked+=1
                assert x==ch['rows'][-1]
    else:
        assert max(xs)-min(xs)<u['q']
    return dict(mode=mode,n=len(xs),proposals=sum(ch['tries'] for ch in chunks),
                replay=checked,replay_s=time.perf_counter()-start,
                cpu_s=sum(ch['cpu_s'] for ch in chunks))
@lru_cache(maxsize=16)
def inverses(q):
    return [(p,(-pow(q,-1,p))%p) for p in primes_le(CUT) if q%p]
def candidates(x,q,s,n):
    # x, q are coprime. x+(s+1)q > CUT.
    if x+(s+1)*q<=CUT or gcd(x,q)!=1: raise ValueError()
    flag=bytearray(b'\1')*n
    for p,inv in inverses(q):
        a=(x*inv-s-1)%p
        if a<n:flag[a::p]=bytes(1+(n-a-1)//p)
    return [i+1 for i,k in enumerate(flag) if k]

def check(args):
    x,q,s,n=args
    start=time.process_time()
    trials=candidates(x,q,s,n)
    hits=[t for t in trials if ok(x+(s+t)*q)]
    return dict(x=x,n=n,hits=hits,candidates=len(trials),cpu_s=time.process_time()-start)
