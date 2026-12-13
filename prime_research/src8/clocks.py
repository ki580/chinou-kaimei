"""Finite predictors of the location of the first prime in a progression.

Inputs are the public specification, never the x sampled for a test.
t starts at 1. Last cell of a probability vector means beyond the horizon.
"""
from math import log, prod, exp, ceil
import numpy as np
from core import primes_le

MAX_P=4093
Z=43
PS=primes_le(MAX_P)

def public(q, factors, R, m, b, lo, hi, bits, length=8, long=64):
    if m not in (1,30) or not 0<=b<m or hi<=lo: raise ValueError()
    if prod(factors)!=q or len(set(factors))!=len(factors): raise ValueError()
    d=prod(1-1/p for p in factors)
    v=prod(1-1/p for p in primes_le(m) if m%p==0 and q%p)
    L=bits*log(2)
    mu=d*L
    end=ceil(length*mu)
    return dict(q=q,factors=factors,R=list(R),s=max(R,default=0),m=m,b=b,
                lo=lo,hi=hi,bits=bits,d=d,L=L,mu=mu,sigma=mu*v,
                end=end,last=ceil(long*mu),v=v,blocks=[ceil(mu*i) for i in range(1,length+1)])
def allowed(u,p):
    if u['q']%p==0: return None
    R={s%p for s in u['R']}
    if len(R)==p: raise ValueError('forbidden pattern')
    if u['m']%p==0:
        a=(-u['b']*pow(u['q'],-1,p))%p
        if a in R: raise ValueError('conditioning zero')
        return np.array([a],dtype=np.int32)
    return np.array([a for a in range(p) if a not in R],dtype=np.int32)
def ratio(u,cut=MAX_P):
    # One-point product S(R + h) / S(R). No true prime labels needed.
    q,m=u['q'],u['m']
    h=np.arange(1,u['end']+1)+u['s']
    out=np.ones(len(h),dtype=np.float64)
    for p in PS:
        if p>cut: break
        if q%p==0: continue
        f=p/(p-1)
        if m%p==0:
            a=(-u['b']*pow(q,-1,p))%p
            out *= f*(h%p!=a)
        elif u['R']:
            residues={s%p for s in u['R']}
            term=np.full(len(h),f*(1-1/(p-len(residues))))
            for s in residues: term[(s-int(h[0]))%p::p]=f
            out*=term
    return out
def survival(hazard):
    p=np.asarray(hazard,dtype=float)
    if p.min()<0 or p.max()>1: raise ValueError("invalid hazard")
    alive=np.empty_like(p)
    alive[:,0]=1
    np.cumprod(1-p[:,:-1],axis=1,out=alive[:,1:])
    return np.column_stack((alive*p,alive[:,-1]*(1-p[:,-1])))
def independent(hazard):
    return survival(np.asarray(hazard)[None,:])[0]
def rates(u):
    return 1.0/(u['d']*np.array([log((u['lo']+u['hi'])//2+h*u['q'])
                    for h in range(u['s']+1,u['s']+1+u['end'])]))
def clock(u,seed,reps,cut=Z,chunk=512):
    # Rao-Blackwell: randomize only the forbidden phases, integrate Bernoulli draws.
    rng=np.random.default_rng(seed)
    phase={p:allowed(u,p) for p in primes_le(cut) if u['q']%p}
    h=np.arange(1,1+u['end'],dtype=np.int32)+u['s']
    alpha=rates(u)*prod(p/(p-1) for p in phase)
    weights=np.zeros(len(h)+1)
    sq=np.zeros(len(h)+1)
    for a in range(0,reps,chunk):
        n=min(reps-a,chunk)
        good=np.ones((n,len(h)),dtype=np.bool_)
        for p,space in phase.items():
            pos=rng.choice(space,n)
            good &= h[None,:]%p != pos[:,None]
        out=survival(good*alpha[None,:])
        weights+=out.sum(axis=0)
        sq+=(out*out).sum(axis=0)
    p=weights/reps
    se=np.sqrt(np.maximum(0.,sq/reps-p*p)/(reps-1))
    return p,se
def forecast(u,seed,reps):
    L,mu,end=u['L'],u['mu'],u['end']
    t=np.arange(1,end+1)
    B=ratio(u)
    w=rates(u)
    poiss=np.exp(-t/mu)*B/mu
    tail=exp(-end/mu)
    p_disc=np.append(poiss/poiss.sum()*(1-tail),tail)
    p_clock,se=clock(u,seed,reps)
    # Flat hazards averaged over the exactly feasible times only.
    can=(B>0)
    cond=w*can/can.mean()
    det=ratio(u,max(len(u['R'])+1,u['m'] if u['m']==1 else 5)) if len(u['R']) else ratio(u,1)
    models=dict(geom=independent(np.ones(end)/mu),
                feasible=independent(cond),tiny=independent(w*det),local=p_disc,
                hazard=independent(w*B),clock=p_clock)
    for p in models.values():
        if not (np.min(p)>=0 and abs(np.sum(p)-1)<1e-9): raise ArithmeticError()
    return dict(public=u,models={k:v.tolist() for k,v in models.items()},ratio=B.tolist(),
                first=poiss.tolist(),se=se.tolist(),seed=seed,reps=reps,
                window_count=float(np.sum(w)),window_ideal=end/mu)
