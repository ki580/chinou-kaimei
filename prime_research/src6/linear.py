"""Linear prediction errors for the raw and log singular series (notes 27,29).
Causality is checked at the level of lags. No differences h enter these filters.
No code in this file was used to precommit study V5.
"""
import math,time
from pathlib import Path
import numpy as np
from scipy.linalg import solve_toeplitz,matmul_toeplitz
from scipy.signal import fftconvolve
from plan import ROOT,DATA,digest,pack,read
from leading import small_primes,taps,mu_table,stats,forward

def covariance(n,cutoff=2_000_003):
    """gamma(d)=covariance on even shifts in units of two. Includes gamma(0)."""
    assert cutoff>=n
    P=small_primes(cutoff)[1:].astype(float)
    w=np.log1p(1/(P-2))
    m0=math.log(2)+np.log1p(-1/(P-1)**2).sum()+(w/P).sum()
    loggamma=np.full(n+1,-np.sum((w/P)**2))
    loggamma[0]+=np.sum(w*w/P)
    u=np.log1p(-1/(P-1)**4)
    v=np.log1p(1/(P-1)**3)-u
    gamma=np.full(n+1,u.sum())
    gamma[0]+=v.sum()
    for i in range(np.searchsorted(P,n,side='right')):
        p=int(P[i])
        loggamma[p::p]+=w[i]**2/p
        gamma[p::p]+=v[i]
    gamma=4*np.expm1(gamma)
    return (2.,gamma),(float(m0),loggamma)

def fit(g,n,variance=0.):
    diag=g[:n].copy()
    diag[0]+=variance
    t=time.perf_counter()
    k=solve_toeplitz(diag,g[1:n+1],check_finite=True)
    seconds=time.perf_counter()-t
    pred=matmul_toeplitz(diag,k)
    sq=np.sum(k*k)
    v=float(g[0]-np.sum(g[1:n+1]*k))
    err=float(np.max(np.abs(pred-g[1:n+1])))
    assert v>0 and err<1.e-5
    return k,dict(n=n,v=variance,mse=v,norm2=float(sq),reg_effect=float(variance*sq),
           ms_scaled=v*n,mslog_scaled=v*n*math.log(n)**2,k_sum=float(sum(k)),
           max_abs_residual=err,seconds=seconds)
def predict(x,k,mean,islog=False):
    t=np.log(np.maximum(1,x)) if islog else x
    z=mean+fftconvolve(t-mean,np.r_[0,k],mode='full')[:len(t)]
    return np.exp(np.minimum(z,math.log(100))) if islog else z
def odd_taps(D,R):
    ds=np.arange(0,2*R*D+1,2)
    K=np.zeros(ds.size)
    mu=mu_table(R)
    for q in range(1,R+1,2):
        if not mu[q]:continue
        idx=slice(q*D//2+1,q*D)
        d=ds[idx]
        c=np.zeros(d.size)
        for r in range(1,q+1):
            if q%r==0 and mu[q//r]: c[d%r==0]+=r*mu[q//r]
        K[idx]+=2*c*np.sin(np.pi*(d/(q*D)-1))**8*128/(35*q*D)
    return K

def shifted(fn):
    vals=np.load(fn.with_suffix('.npy'))[0].astype(float)
    return vals/read(fn.with_suffix('.json'))['norm'][0]
def v5_reanalysis(folder,max_lag):
    from leading import hardy
    cfg=read(folder/'schedule.json')
    D,R,H=cfg['D'],cfg['R'],cfg['H']
    obs=shifted(folder/'obs')
    check=shifted(folder/'check')
    # The last ceil(D/2) entries of the observation set were suppressed in V5.
    # Leave a guard at the end, so short-lag forecasts do not use placeholders.
    idx=np.arange(H//2,H-(D+1)//2)
    ys=check[:len(idx)]
    hl=hardy(cfg)[0]
    S=hl[idx]
    def sc(y,z):
        t=stats(y,z[idx])
        t['rmseR']=t['rmse']*R
        return t
    C=covariance(max_lag)
    rows={}
    for lbl,ker in [('v5',taps(D,R)),('odd',odd_taps(D,R))]:
        f=lambda x: fftconvolve(x,ker,mode='full')[:H]
        rows[lbl]=dict(real=sc(ys,f(obs)),hl=sc(S,f(hl)))
    for n in [2**j for j in range(5,20) if 2**j<=max_lag]:
        for h,(m,g) in enumerate(C):
            k,d=fit(g,n)
            rows[('log' if h else 'raw')+str(n)]=dict(
                real=sc(ys,predict(obs,k,m,h)),hl=sc(S,predict(hl,k,m,h)),theory=d)
    return dict(b=cfg['b'],H=H,D=D,R=R,hl_vs_real=sc(ys,hl),fits=rows)
def constant(cutoff=2_000_003):
    p=small_primes(cutoff)[1:].astype(float)
    return .25*math.exp(float(np.sum(np.log1p(-1/p)+np.log1p(p*p/(p-1)**3))))
def explore():
    c=constant()
    out=dict(C=c,v5_limit=math.sqrt(7*c),odd_limit=math.sqrt(4*c),studies={})
    print({k:v for k,v in out.items() if k!='studies'})
    for b in (33,35,39):
        res=v5_reanalysis(DATA/'v5'/'eval'/str(b),16384)
        out['studies'][str(b)]=res
        print(b,res['hl_vs_real']['rmse'])
        for k,r in res['fits'].items():
            t=r.get('theory',{})
            print(k,*('%.6g'%r[a]['rmse'] for a in ('real','hl')),
                  '%.6g'%(t.get('mslog_scaled' if 'log' in k else 'ms_scaled',0)),
                  '%.2g'%t.get('max_abs_residual',0))
    pack(DATA/'v5'/'exploratory.json',out)
if __name__=='__main__':explore()
