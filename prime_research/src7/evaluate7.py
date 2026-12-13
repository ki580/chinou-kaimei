"""Finite accuracy of the scale and the clock, evaluated only after writing forecasts."""
import numpy as np
from math import sqrt, exp
from collections import Counter
def _mean_sd(x):
    return [float(np.mean(x)),float(np.std(x,ddof=1))]
def score(fcasts,checks):
    n=len(fcasts)
    assert n==len(checks)
    H=np.array([f['H']['z4093'] for f in fcasts])
    ell=np.log(H)
    wall=fcasts[0]['D']
    assert all(f['D']==wall and f['end']>=wall and f['end']>=int(4*x)
               for x,f in zip(H,fcasts))
    gaps=np.array([c['hits'][0] if c['hits'] else np.inf for c in checks])
    event=(gaps<=wall).astype(float)
    key='z4093'
    prob=np.array([f['p'][key] for f in fcasts])
    if np.any(prob<=0)|np.any(prob>1): raise ArithmeticError
    brier=(prob-event)**2
    predictors={}
    for p in [*fcasts[0]['p'],'frozen_mean','fit_event']:
        if p=='frozen_mean': v=np.full(n,np.mean(prob))
        elif p=='fit_event': v=np.full(n,np.mean(event))
        else:v=np.array([f['p'][p] for f in fcasts])
        loss=(v-event)**2
        delta=loss-brier
        predictors[p]=dict(brier=float(loss.mean()),delta=float(delta.mean()),
            se=float(delta.std(ddof=1)/sqrt(n)),forecast=float(v.mean()))
    cdf={}
    for y in [.1,.25,.5,.6931471805599453,1.,2.,2.995732273553991,3.,4.]:
        ideal=1-exp(-y)
        cdf[str(y)]=dict(n=int((gaps<=y*H).sum()),prob=float((gaps<=y*H).mean()),ideal=ideal)
    order=np.argsort(H,kind='stable')
    sub=[]
    for group in np.array_split(order,4):
        sub.append(dict(n=len(group),gmean_H=float(np.exp(ell[group].mean())),
            actual=float(event[group].mean()),predicted=float(prob[group].mean()),
            brier=float(brier[group].mean()),pre_one=float((gaps[group]<=H[group]).mean())))
    u=gaps/H
    # Two directions of empirical discrepancy on the closed interval [0,4].
    a=np.sort(u[u<=4])
    y=-np.expm1(-a)
    ks=max(abs((u<=4).mean()-(1-exp(-4))),float(np.max(np.arange(1,len(a)+1)/n-y,initial=0)),
           float(np.max(y-np.arange(len(a))/n,initial=0)))
    counts=np.empty((n,4),dtype=np.int64)
    # Right-closed bins (0,1],...,(3,4].
    for j in range(4):
        counts[:,j]=[sum(j*x<t<=(j+1)*x for t in c['hits']) for x,c in zip(H,checks)]
    total=counts.sum(axis=1)
    return dict(n=n,D=wall,lnH=_mean_sd(ell),common_event=int(event.sum()),Brier=predictors,
                cdf=cdf,ks4=float(ks),quartiles=sub,
                counts_mean=counts.mean(axis=0).tolist(),counts_cov=np.cov(counts.T).tolist(),
                count4=_mean_sd(total),count4_hist={str(int(k)):v for k,v in sorted(Counter(total).items())},
                end_time_total=sum(f['end'] for f in fcasts),
                total_checks=sum(c['gmp'] for c in checks),candidates=sum(c['candidates'] for c in checks),
                prime_hits_including_longer_windows=sum(len(c['hits']) for c in checks),
                wheel_cpu_s=sum(c['wheel_ns'] for c in checks)*1.e-9,
                verify_cpu_s=sum(c['verify_ns'] for c in checks)*1.e-9)
