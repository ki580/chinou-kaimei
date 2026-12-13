"""Shifted pairs, study V6b. The forecast file contains only the second half.
Four filters per memory length, with a priori white noise approximation."""
import math,time
import numpy as np
from scipy import fft
from scipy.signal import fftconvolve
from plan import ROOT,DATA,digest,read,pack
import leading as l
import linear as u

def collect(cfg,mode,folder):
    tic=time.perf_counter()
    primes=l.small_primes(math.isqrt(2*cfg['X']))[1:]
    H,B,h0=cfg['H'],cfg['B'],cfg['h0']
    out=np.zeros(H,dtype=np.int64)
    den=[]
    norm=0.
    err=0.
    for i,lo in enumerate(cfg[mode]):
        x=l.oddsegment(lo+1,B//2,primes)
        y=l.oddsegment(lo+h0-H+1,B//2+H,primes)
        n=int(x.sum())
        den.append(n)
        norm+=n/math.log(lo+h0+B/2)
        freq=fft.rfft(x.astype(float),n=len(y))
        cc=fft.irfft(fft.rfft(y.astype(float))*freq.conj(),n=len(y))[:H]
        r=np.rint(cc)
        err=max(err,float(np.max(abs(r-cc))))
        assert r.min()>=0 and r.max()<=n and err<1.e-6
        out+=r.astype(np.int64)
        if (i+1)%128==0: print(mode,i+1,round(time.perf_counter()-tic,1),flush=True)
    assert out.max()<2**32 and norm>0
    if mode=='obs':
        # Neither the target itself nor future lags can contribute to each output.
        # Here only the final lag of the entire array is necessarily unused.
        out[-1]=0
    else:out=out[H//2:]
    path=folder/(mode+'.npy')
    np.save(path,out.astype(np.uint32))
    pack(folder/(mode+'.json'),dict(sha256=digest(path),denoms=den,norm=norm,
       max_rounding_residual=err,elapsed_s=time.perf_counter()-tic,
       backend='cpp' if l._odds else 'python'))
    return out/norm,norm
def filters(obs,H,D,R,norm,ns):
    assert len(obs)==H and max(ns)<=H//2
    tick=time.perf_counter()
    C=u.covariance(max(ns))
    sec=time.perf_counter()-tick
    tic=time.perf_counter()
    f=lambda K:fftconvolve(obs,K,mode='full')[H//2:H]
    fs={'parity':np.full(H//2,2.),'mean':2*f(l.taps(D,1)),
        'v5':f(l.taps(D,R)),'odd':f(u.odd_taps(D,R))}
    tm={'covariance_s':sec,'basics_s':time.perf_counter()-tic}
    fits={}
    for n in ns:
        for h,(m,g) in enumerate(C):
            for reg in (False,True):
                tic=time.perf_counter()
                v=((.5 if h else 2)/norm if reg else 0.)
                k,fit=u.fit(g,n,v)
                name=('log' if h else 'raw')+('r' if reg else '')+str(n)
                fs[name]=u.predict(obs,k,m,h)[H//2:]
                fit['fit_eval_seconds']=time.perf_counter()-tic
                fits[name]=fit
    return fs,tm,fits
def reference(cfg,cutoff=100003):
    H=cfg['H']
    b,s=l.series((0,),cfg['h0'],H//2,l.small_primes(cutoff))
    return s/b
def score(y,fs,h0):
    out={}
    for name,z in fs.items():
        row=l.stats(y,z)
        ind=int(np.argmax(abs(y-z)))
        row.update(worst_h=h0+2*ind,worst_y=float(y[ind]),worst_f=float(z[ind]))
        out[name]=row
    return out
def run(stage,b,h,n,ns,folder):
    folder.mkdir(parents=True,exist_ok=True)
    cfg=l.schedule(stage+'_v6',b,h,n)
    cfg['lags']=ns
    pack(folder/'schedule.json',cfg)
    obs,norm=collect(cfg,'obs',folder)
    tick=time.perf_counter()
    fs,timings,fits=filters(obs,cfg['H'],cfg['D'],cfg['R'],norm,ns)
    tic=time.perf_counter()
    fs['hl']=reference(cfg)
    timings['hl_s']=time.perf_counter()-tic
    path=folder/'pred.npy'
    np.save(path,np.stack(list(fs.values())))
    sha=digest(path)
    pack(folder/'pred.json',dict(sha256=sha,elapsed_s=time.perf_counter()-tick,
        timings=timings,names=list(fs),fits=fits))
    print('filters',round(time.perf_counter()-tick,2),flush=True)
    y,_=collect(cfg,'check',folder)
    assert digest(path)==sha
    scores=score(y,fs,cfg['h0'])
    pack(folder/'score.json',scores)
    for name,sc in scores.items():print(b,name,'%.7f'%sc['rmse'],flush=True)
