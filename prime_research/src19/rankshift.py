"""Finite rank-shift forecasts. Inputs are b and the primes up to 2*b*log(2)."""
from crossing import bins, NU, trajectories, selected, TS
from math import log, sqrt, ceil, floor, pi
import numpy as np

C=float(np.euler_gamma)+log(2*pi)-1.
def displacement(m,L,q):
    return m/(2*L)*(log(m*L/q)+C)
def forecasts(b,mc=2**17):
    L,v,qs=bins(b)
    last=ceil(2.3*L*v)
    sums=trajectories(b,last)
    S=dict(b=b,L=L,v=v,qs=qs,mc=mc,curves=[],forecast='linear/shift from the singular series')
    needs={}
    for i in range(2):
        k=int(np.searchsorted(sums[i],L))
        assert 0<k<last
        sd=v*sqrt(L*NU[i])
        for t in TS:
            m=k+floor(t*sd)
            assert m>0
            rows=[]
            for a,q in enumerate(qs):
                drift=displacement(m,L,q)
                assert drift>1.
                j=len(rows)
                row=dict(q=q,delta=drift)
                rows.append(row)
                for idx,which in ((m,'base'),(m+1,'next'),(m+floor(drift),'before'),(m+floor(drift)+1,'after')):
                    needs.setdefault(idx,[]).append((a,row,which))
            S['curves'].append(dict(i=i+1,k=k,t=t,m=m,scale=sd,rows=rows))
    S['maxk']=max(a['m'] for a in S['curves'])
    for j,p in selected(b,needs):
        for a,r,w in needs[j]:
            r[w]=p[a,:r['q']].copy()
    for h in S['curves']:
        i=h['i']
        excess=np.zeros((2,mc))
        rng=np.random.Generator(np.random.PCG64([24,b,h['m'],i]))
        for r in h['rows']:
            q,d=r['q'],r['delta']
            p=r.pop('base')
            p1=r.pop('next')
            w=d-floor(d)
            p2=(1-w)*r.pop('before')+w*r.pop('after')
            a=np.arange(q)
            score=log(q)*((a==0) if i==1 else (1./(1.+a)))
            U=rng.random(mc)
            r['linear']=float((p+d*(p1-p))@score)
            for j,(label,pr) in enumerate([('base',p),('shift',p2)]):
                cdf=pr.cumsum()
                assert abs(cdf[-1]-1)<1e-9
                cdf[-1]=1.
                r[label]=float(pr@score)
                r[label+'_variance']=float(pr@((score-r[label])**2))
                if i==1:
                    excess[j]+=score[0]*(U<cdf[0])
                else:
                    excess[j]+=score[np.searchsorted(cdf,U)]
        for label in ('base','linear','shift','base_variance','shift_variance'):
            h[label]=sum(r[label] for r in h['rows'])
        h['prob0'],h['prob1']=np.mean(excess>=L,axis=1).tolist()
    return S
