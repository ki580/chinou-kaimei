"""V27. Test correction inside the transition J/k ~ 1. No fitting."""
import numpy as np, scipy.special as sf
import math, time, sys
from sympy import factorint
import spectrum as sp
from mean25 import fast
from plan import ROOT,DATA,read,pack,digest
DIR=DATA/'v27'
J=[511,2047,4095,8191,10239,12287,16383,24575,32767]
used=[1,2,3,5,6,7,10,60,210,2310]
def schedule():
    old={int(a)//2 for a in read(DATA/'v25/eval.json')}
    old.update(np.load(DATA/'v26/forecasts.npz')['k'].tolist())
    fresh=[k for k in range(10001,10401) if k not in old]
    return np.array(fresh+used,dtype=np.int64),len(fresh)
def I(z):
    m=np.floor(z)
    return .5*np.log(2*np.pi)-z+(m+.5)*np.log(z)-sf.gammaln(m+1)
def pairs(B):
    # All orientations of an odd squarefree n, n<=B. If n and k share a factor omit n.
    terms=[(1,1.,1.)]
    for p in sp.primes_le(B)[1:]:
        v=-1./((p-1)**2+2)
        terms.extend([(n*p,y*a,h*v) for n,y,h in terms if n*p<=B for a in (1./p,float(p))])
    n,y,h=map(np.array,zip(*terms))
    return n,y,h
def correction(ks,js,B=3000):
    p=np.array(sp.primes_le(1000000)[1:],dtype=float)
    const=np.prod(1+2/(p-1)**2)
    n,y,h=pairs(B)
    print('signed variants',len(n),'bound',B,flush=True)
    out=np.empty((len(js),len(ks)))
    for t,k in enumerate(ks):
        factors=[int(p) for p in factorint(int(k)) if p>2]
        i=np.gcd(n,k)==1
        shifts=[(1,1.)]
        for p in factors:
            shifts.extend([(a*p,g/(p-2)) for a,g in shifts])
        w=2*const*math.prod((p-1)*(p-2)/((p-1)**2+2) for p in factors)
        kh=(w*h[i])[None,:]
        z=(k/np.asarray(js))[:,None]*y[i][None,:]
        out[:,t]=sum(g*np.sum(kh*I(z/a),axis=1) for a,g in shifts)
    return out
def run(ks):
    pred=[]
    s=np.zeros(len(ks))
    cor=sp.Correction()
    t=time.perf_counter()
    it=iter(sp.mods(max(J)))
    item=next(it,None)
    for j in J:
        while item is not None and item[0]<=j:
            q,ps=item
            a,_,_,_,_=sp.spectrum(q,ps,cor)
            s+=a[ks%q]
            item=next(it,None)
        pred.append(s.copy())
        print('F',j, time.perf_counter()-t,flush=True)
    return np.array(pred)
def freeze():
    DIR.mkdir(exist_ok=True)
    k,num=schedule()
    t=time.perf_counter()
    pred=run(k)
    d=time.perf_counter()
    adj=correction(k,J)
    sub=correction(k[::8],J,18000)
    dt=time.perf_counter()
    np.savez(DIR/'pred.npz',k=k,pred=pred,adj=adj,sub=sub)
    pack(DIR/'freeze.json',dict(src={p:digest(ROOT/p) for p in ('src20/batch27.py','src20/spectrum.py','src20/mean25.py','src20/mean25.cpp','data/v27/pred.npz')},J=J,n=num,time=[d-t,dt-d],metric='RMS predicted minus actual R with and without signed integral and small k divergence renormalization on diagnostic subset. Check signed integral truncation on every 8th item.'))
def evaluate():
    meta=read(DIR/'freeze.json')
    assert all(digest(ROOT/p)==h for p,h in meta['src'].items())
    src=np.load(DIR/'pred.npz')
    k,p,a,sub=(src[name] for name in ('k','pred','adj','sub'))
    r=fast(2*k,read(DATA/'v25/freeze.json')['B'])-2*k+np.log(2*k)+sp.G
    n=meta['n']
    B=np.array([sum(np.log(t)/(t-1) for t in factorint(int(v)) if t>2) for v in k])
    lim=r-sp.G-np.log(2*k)+np.euler_gamma+np.log(2)+B
    res={}
    rms=lambda z:float(np.mean(z*z)**.5)
    for t,j in enumerate(J):
        e=p[t]-r
        f=e+a[t]
        row=dict(raw=rms(e[:n]),new=rms(f[:n]),max=float(max(abs(f[:n]))),truncation=float(max(abs(a[t,::8]-sub[t]))),
                 small_raw=rms(e[n:]),small_new=rms(f[n:]),small_limit=rms((p[t]-np.log(j)-lim)[n:]))
        print(j,row,flush=True)
        res[j]=row
    pack(DIR/'summary.json',dict(r=r.tolist(),table=res))
if __name__=='__main__':{'freeze':freeze,'eval':evaluate}[sys.argv[1]]()
