"""Finite predictions for the scores R1, R2. No sample of prime gaps here."""
from math import log, sqrt, pi, floor, ceil, erf
from core import primes_le
import numpy as np

TS=(-2,-1,0,1,2)
NU=(log(2),2*log(2)+.5-pi*pi/6)
def bins(b):
    L=b*log(2); v=log(L)
    return L,v,primes_le(int(2*L))

def trajectories(b,last):
    L,v,qs=bins(b)
    # Each row contains Pr[empty=0..q-1]. Independent rows.
    n=np.array(qs)[:,None]-1
    d=np.arange(max(qs))[None,:]
    p=(n==d).astype(float)
    prob=np.minimum(d/n,1.)
    sums=np.zeros((2,last+1))
    w=np.log(n+1.)
    a=1/(1.+d)
    for k in range(last+1):
        sums[:,k]=np.sum(p[:,0]*w[:,0]),np.sum(p*w*a)
        moving=p*prob
        p-=moving
        p[:,:-1]+=moving[:,1:]
    return sums

def selected(b,kk):
    L,v,qs=bins(b)
    n=np.array(qs)[:,None]-1
    d=np.arange(max(qs))[None,:]
    p=(n==d).astype(float)
    prob=np.minimum(d/n,1.)
    for k in range(max(kk)+1):
        if k in kk:
            yield k,p.copy()
        t=p*prob
        p-=t
        p[:,:-1]+=t[:,1:]

def predict(b,mc=2**18):
    L,v,qs=bins(b)
    last=ceil(3*L*v)
    s=trajectories(b,last)
    out=dict(b=b,L=L,v=v,qs=qs,mc=mc,models=[])
    need=set()
    for i in range(2):
        k=int(np.searchsorted(s[i],L))
        assert 0<k<last
        sd=v*sqrt(L*NU[i])
        obj=dict(center=k,asymptotic=L*(v+float(np.euler_gamma)-i),scale=sd,curve=[])
        for t in TS:
            m=k+floor(t*sd)
            assert m>0
            need.add(m)
            obj['curve'].append(dict(m=m,t=t,normal=(1+erf(t/sqrt(2)))/2,mean=float(s[i,m])))
        out['models'].append(obj)
    out['maxk']=ceil(max(1.5*out['models'][0]['center'],max(need)+5*v*sqrt(L)))
    for m,p in selected(b,need):
        for i,model in enumerate(out['models']):
            group=[row for row in model['curve'] if row['m']==m]
            if not group:continue
            assert len(group)==1
            rng=np.random.Generator(np.random.PCG64([22,b,m,i]))
            trials=np.zeros(mc)
            variance=0.
            for q,dist in zip(qs,p):
                dist=dist[:q]
                cdf=dist.cumsum()
                assert abs(cdf[-1]-1)<1.e-9
                cdf[-1]=1.
                vals=log(q)*(np.arange(q)==0 if i==0 else 1/(np.arange(q)+1.))
                u=dist@vals
                variance+=dist@((vals-u)**2)
                if i==0:
                    trials+=log(q)*(rng.random(mc)<cdf[0])
                else:
                    trials+=vals[np.searchsorted(cdf,rng.random(mc))]
            group[0].update(box=float(np.mean(trials>=L)),var=float(variance))
    return out
