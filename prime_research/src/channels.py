"""Compare ways of reading the same past sieve. The four channels all come
from exactly the same x and cut-off z as the binary masks in masks.py.
"""
from plan import *
from core import *
from masks import describe, percentile
from math import exp
from itertools import groupby
import bisect
import numpy as np

LEVELS=(1,2,3,0)  # 0 denotes all, only in this module
GAMMA=0.5772156649015329

def factor_stream(x,H,z):
    if x-H<=z: raise ValueError("past interval too small")
    res=[[] for _ in range(H)]
    for p in primes_le(z):
        for i in range((x-1)%p,H,p): res[i].append(p)
    return res

def channel_reader(factors,width,lo,rank):
    """Predict x given a list of (possibly empty) lists, never x itself."""
    seen=set()
    residue=0
    M=1
    for j,f in enumerate(factors,1):
        for p in (f[:rank] if rank else f):
            if p in seen: continue
            residue,M=crt_step(residue,M,j,p)
            seen.add(p)
            if M>=width:
                y=first_in(residue,M,lo)
                if y>=lo+width: raise ArithmeticError("impossible signal")
                return [j,y,M.bit_length(),len(seen)]
    return None

def forecasts(b):
    """No observations used. Mean crossing in a model with independent slots
    on each p-column. Exact mean log product in the full-factor phase world."""
    p=params(b)
    L,ell,z=p["L"],p["ell"],p["z"]
    P=np.asarray(primes_le(z),dtype=float)
    logp=np.log(P)
    alpha=np.zeros((len(P),3))
    dist=np.array([1.,0.,0.])
    for j,v in enumerate(P):
        alpha[j]=np.cumsum(dist)
        dist=dist*(1-1/v)+np.r_[0.,dist[:-1]]/v
    result={}
    for rank in LEVELS:
        a=alpha[:,rank-1] if rank else np.ones_like(P)
        asym=(exp(GAMMA)*L/log(2))*(1 if rank==1 else
             1/log(ell) if rank==2 else 2/(log(ell)**2)) if rank else L/ell
        DR=float(np.sum(((P>L)*logp/P)*a))
        def expected(t):
            u=t/P
            fl=np.floor(u)
            seen=1-np.power(1-a,fl)*(1-(u-fl)*a)
            return float(np.sum(logp*seen))
        low,high=0,12*L
        for _ in range(35):
            mid=(low+high)/2
            if expected(mid)<L: low=mid
            else: high=mid
        result[str(rank)]=dict(asym=asym,D=DR,cutoff=L/DR,slot_mean_cross=high)
        if not rank:
            rest=P>high
            slope=float(np.sum(logp[rest]/P[rest]))
            v=high/P[rest]
            variance=float(np.sum(logp[rest]**2*v*(1-v)))
            sd=variance**.5/slope
            result[str(rank)].update(slope=slope,variance_logM=variance,sd_H=sd,
                     ci90=[high-1.64485362695147*sd,high+1.64485362695147*sd])
    return result

def predict(xs,par,examples):
    b=par["b"]
    X=1<<b
    H=ceil(12*par['L'])
    for i,x in enumerate(xs):
        f=factor_stream(x,H,par['z'])
        preds=[channel_reader(f,X,X,r) for r in LEVELS]
        # Stream commitment. Full traces can be regenerated from x.gz.
        token=hashlib.sha256(json.dumps(f,separators=(',',':')).encode('ascii')).hexdigest()
        if i<2: examples.append(f)
        yield [token,preds]

def score(folder,par):
    f=read(folder/'forecast.json')
    n=0
    arrays=[[] for _ in LEVELS]
    errors=[[] for _ in LEVELS]
    for x,(token,preds) in zip(load_rows(folder/'x.gz'),load_rows(folder/'pred.gz'),strict=True):
        n+=1
        prior=10**20
        for i,pred in enumerate(preds):
            if pred is None:
                if prior<10**20: raise ArithmeticError('non-monotone censoring')
                continue
            h,y,m,k=pred
            if y!=x or h>prior: raise ArithmeticError('bad position')
            arrays[i].append(h)
            prior=h
    result={}
    for i,rank in enumerate(LEVELS):
        a=arrays[i]
        theory=f[str(rank)]
        entry=dict(H=describe(a),censored=n-len(a),theory=theory)
        if not rank:
            t=theory['slot_mean_cross']
            sd=theory['sd_H']
            Z=[(h-t)/sd for h in a]
            entry['clt']=dict(sd=float(np.std(Z,ddof=1)),quantiles=describe(Z),
                coverage90=sum(abs(u)<=1.64485362695147 for u in Z)/n,
                coverage90_continuity=sum(abs(h-.5-t)<=1.64485362695147*sd for h in a)/n)
        for name in ('asym','cutoff','slot_mean_cross'):
            t=theory[name]
            entry[name]=dict(median_ratio=percentile(a,.5)/t,frac_done=sum(h<=t for h in a)/n,
                             median_abs_relative=percentile([abs(h-t)/t for h in a],.5))
        result[str(rank)]=entry
    return dict(params=par,n=n,cap=ceil(12*par['L']),channels=result)

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,'channels',b)
    j=Journal(folder)
    par=params(b)
    rg=randgen(stage,'mask',b)
    pack(folder/'forecast.json',forecasts(b))
    j.step('theory',['forecast.json'])
    emit(folder/'x.gz',(2**b+rg.getrandbits(b) for i in range(n)))
    examples=[]
    emit(folder/'pred.gz',predict(load_rows(folder/'x.gz'),par,examples))
    emit(folder/'examples.gz',examples)
    j.step('create_and_recover',['x.gz','pred.gz','examples.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'channels',b,n,[(o['H']['median'],round(o['theory']['slot_mean_cross'],1),o['censored']) for o in result['channels'].values()],flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'channels'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
