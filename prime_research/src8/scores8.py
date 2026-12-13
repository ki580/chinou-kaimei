"""Evaluate the discrete first-hit law and the count at two horizons."""
from math import log
import numpy as np
import clocks

def pair(u):
    return dict(mean=float(np.mean(u)),se=float(np.std(u,ddof=1)/len(u)**.5))
def counts(vals,u,n):
    s,q=u['s'],u['q']
    theory=sum(1/log((u['lo']+u['hi'])//2+h*q) for h in range(s+1,s+n+1))/u['d']
    a=np.array(vals)
    return dict(nrow=len(vals),horizon=n,approx=n/u['mu'],theory=theory,
                observed=pair(a),variance=float(np.var(a,ddof=1)),
                skew=float(np.mean((a-a.mean())**3)/max(a.std(),1.e-15)**3),
                quantiles=np.quantile(a,[.025,.5,.975]).tolist())
def score(pred,rows):
    u=pred['public']
    end=u['end']
    mu=u['mu']
    n=len(rows)
    assert all(r['n'] in (end,u['last']) and
               r['hits']==sorted(set(r['hits'])) and
               all(1<=h<=r['n'] for h in r['hits']) for r in rows)
    y=np.array([min(r['hits'][0]-1,end) if r['hits'] else end for r in rows])
    if np.any(np.array(pred['ratio'])[y[y<end]]<=0): raise ArithmeticError('impossible prime')
    allowed=np.array(pred['ratio'])>0
    vals=np.bincount(y,minlength=end+1)
    freq=vals/n
    C=np.arange(1,end+1)
    before=1-np.exp(-C/mu)
    nstep=np.array([sum(t<=end for t in r['hits']) for r in rows])
    ext=[len(r['hits']) for r in rows if r['n']==u['last']]
    k0=round(.1*u['sigma'])
    ks=sorted(set([1,5,k0,round(u['sigma']),round(2*u['sigma'])]))
    out=dict(n=n,count=counts(nstep,u,end),count_ext=counts(ext,u,u['last']),
             cpu_s=sum(r['cpu_s'] for r in rows),checks=sum(r['n'] for r in rows),
             candidates=sum(r['candidates'] for r in rows),primes=sum(len(r['hits']) for r in rows),
             hits=vals.tolist(),censor=int(vals[-1]),k10=k0,
             ks_exp=float(max(abs(np.cumsum(freq)[:-1]-before))),
             max_clock_se=max(pred['se']),
             models={},delta={})
    predictions={}
    for name,v in pred['models'].items():
        p=np.array(v)
        rank=np.argsort(-p[:-1],kind='stable')
        if name=='feasible':rank=np.argsort(~allowed,kind='stable')
        place=np.empty(end+1,dtype=int);place[rank]=C;place[end]=end+1
        if np.any(p[y]<=0):raise ArithmeticError(name)
        preds=dict(nats=-np.log(p[y]),brier=1-2*p[y]+p@p+np.zeros(n),
                   **{'top'+str(k):(place[y]<=k).astype(float) for k in ks})
        predictions[name]=preds
        out['models'][name]=dict(
            first=(rank[:10]+1).tolist(),mass10=float(np.sum(p[rank[:k0]])),
            tv_emp=float(.5*np.sum(abs(p-freq))),
            ks_emp=float(max(abs(np.cumsum(freq-p)))),
            **{k:pair(a) for k,a in preds.items()})
    for a,b in [('local','feasible'),('hazard','feasible'),('clock','feasible'),
                ('clock','local'),('clock','hazard'),('clock','tiny')]:
        out['delta'][a+'-'+b]={k:pair(predictions[a][k]-predictions[b][k]) for k in predictions[a]}
    return out
