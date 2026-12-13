"""Finite-grid Gaussian decision experiment for Chapters 127--131.
No primes as input. Approximation error checked by refinement, not certified
interval arithmetic. Run with --full for the larger refinements.
"""
from math import asin, pi, sqrt, exp
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import ndtr, owens_t
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.fft import rfft, irfft, next_fast_len

def phi(x):
    return exp(-0.5*x*x)/sqrt(2*pi)

def pair(x):
    return ndtr(x)+2*owens_t(x,sqrt(3.0))

def exact_three():
    cut=brentq(lambda z:pair(z)-ndtr(-z),-1,1,xtol=1e-14)
    def final(x):
        return max(pair(2*x),ndtr(-2*x))
    def late(x):
        m=cut-2*x
        return (quad(lambda z:phi(z)*ndtr(-2*x-z),-np.inf,m,epsabs=1e-13)[0]+
                quad(lambda z:phi(z)*pair(2*x+z),m,np.inf,epsabs=1e-13)[0])
    def early(x):return pair(x*sqrt(2))
    def density(x):return sqrt(2)*phi(sqrt(2)*x)
    root=brentq(lambda z:late(z)-early(z),0,1.5)
    def improve(a):
        return quad(lambda x:density(x)*(early(x)-late(x)),a,6,epsabs=1e-12)[0]
    v=quad(lambda z:phi(z)*final(z*sqrt(.75)),-10,10,points=[cut/sqrt(3)],epsabs=1e-14,epsrel=1e-12)[0]
    return dict(sign=5/6+asin(sqrt(3)/4)/(2*pi),cut=cut,end=v,h=.5,
                early_cut=root,half=v+improve(.5),at_root=v+improve(root))

def normal_step(step,sigma):
    m=int(np.ceil(8.5*sigma/step))+1
    grid=np.arange(-m,m+1)*step
    h=ndtr((grid+step*.5)/sigma)-ndtr((grid-step*.5)/sigma)
    return h/h.sum()

def policy(times,step=.025,stages=4,radius=7.,batch=48):
    # At fixed initial y the one-dimensional random walk variable is c.
    # Gaussian increments are rounded to the nearest multiple of step.
    M=int(round(radius/step))
    grid=np.arange(-M,M+1)*step
    times=np.asarray(times,dtype=float)
    assert times[-1]==.75 and np.all(np.diff(times)>0) and times[0]>0
    kernels=[normal_step(step,s) for s in np.sqrt(np.diff(np.r_[0.,times]))]
    def plan(h):
        size=len(h)
        n=next_fast_len(len(grid)+2*(size-1),real=True)
        return n,(size-1)//2,rfft(h,n)
    plans=[plan(h) for h in kernels]
    def conv(U,j):
        n,m,fft=plans[j]
        a=np.pad(U,((0,0),(m,m)),mode="edge")
        return irfft(rfft(a,n=n,axis=-1)*fft,n=n,axis=-1)[:,2*m:2*m+len(grid)]
    rows=[]
    subgrid=np.linspace(-3,3,13)
    prev=pair(grid)
    for k in range(1,stages+1):
        if k==1:
            vals=prev
        else:
            vals=np.empty_like(prev)
            for offset in range(0,len(grid),batch):
                y=grid[offset:offset+batch,None]
                plus=y+grid
                U=ndtr(2*(y-grid))
                for j in range(len(times)-1,-1,-1):
                    A=np.interp(plus/sqrt(1.-times[j]),grid,prev)
                    U=conv(np.maximum(A,U),j)
                vals[offset:offset+len(y)]=U[:,M]
        rows.append(dict(k=k,at0=float(vals[M]),curve=np.interp(subgrid,grid,vals).tolist(),
                         worst_decrease=float(min(0,np.min(np.diff(vals))))))
        prev=vals
    return dict(grid=times.tolist(),step=step,radius=radius,x=subgrid.tolist(),values=rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    ap.add_argument('--output',default='data/v9/gaussian.json')
    args=ap.parse_args()
    results=dict(three=exact_three(),finite=[])
    print(results['three'],flush=True)
    trials=[(1,.02,16),(1,.01,12),(2,.02,5),(4,.02,6),(8,.02,6),(16,.02,6)]
    if args.full:trials+=[(8,.01,6),(16,.01,6),(32,.01,6),(64,.01,6)]
    for m,dx,k in trials:
        out=policy(.75*np.arange(1,m+1)/m,dx,k)
        print(m,dx,[round(d['at0'],9) for d in out['values']],flush=True)
        results['finite'].append(out)
        path=Path(args.output)
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':
    main()
