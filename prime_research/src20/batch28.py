"""V28. Untouched stratified intervals, exact consecutive primes with primesieve."""
from plan import DATA,ROOT,randgen,pack,read,digest
import ctypes as ct, sys, os, math, numpy as np, scipy.special as sf, time
import spectrum as sp
from mean25 import fast
from concurrent.futures import ThreadPoolExecutor
from core import primes_le
DIR=DATA/'v28'
J=np.array([1,2,3,4,6,9,13,21,32])
K=np.arange(1,4097)
D=2*K
BITS=[50,57,60]
N=16
W=1<<32
def schedule(b):
    rng=randgen('eval','28/blocks',b)
    step=(1<<b)//N
    return [[x,x+W] for x in [(1<<b)+i*step+rng.randrange(step-W-8192) for i in range(N)]]
def count(block):
    lo,hi=block
    fun=ct.CDLL(str(ROOT/'lab'/('gap28.dll' if os.name=='nt' else 'gap28.so'))).gap28
    fun.argtypes=[ct.c_uint64,ct.c_uint64,ct.c_void_p]
    fun.restype=ct.c_int
    a=np.zeros((len(J),4097),np.uint64)
    code=fun(lo,hi,a.ctypes.data)
    assert code==0 and min(a.sum(axis=1))==max(a.sum(axis=1)) and a[:,0].sum()==0,code
    return a[:,1:]
def test():
    from sympy import primerange
    for lo in [3,19,20,21,10**8,10**13+49]:
        hi=lo+10003
        p=np.array(list(primerange(lo,hi+8192)),np.int64)
        n=np.sum(p<hi)
        a=count((lo,hi))
        for j,r in zip(J,a):
            assert np.all(r==np.bincount((p[j:j+n]-p[:n])//2,minlength=4097)[1:])
    print('5 blocks ok',flush=True)
def pair():
    s=np.full(len(K),2*sp.C2)
    for p in primes_le(K[-1])[1:]:s[p-1::p]*=(p-1)/(p-2)
    return s
def corrections():
    A=D-fast(D,read(DATA/'v25/freeze.json')['B'])
    smooth=np.log(D)+sp.G
    short=sum(v[K%q] for q,v in sp.build(31)[0].items())
    return A,smooth,smooth-short
def pmf(m,x):
    u=np.maximum(0,m)
    return np.where(m>=0,np.exp(sf.xlogy(u,x)-x-sf.gammaln(1+u)),0.)
def models(ell,s,A,sm,S31):
    x=D/ell
    m=(J-1)[:,None]
    p,p1,p2=[pmf(m-i,x) for i in range(3)]
    # odd lattice geometric waiting times with the same mean per step
    z=2/ell
    g=np.exp(sf.gammaln(K)-sf.gammaln(m+1)-sf.gammaln(np.maximum(K-m,1))+J[:,None]*np.log(z)+(K-J[:,None])*np.log1p(-z))
    g[K<=m]=0
    out={"geometric":g,"HL":s/ell*p}
    d1=p-p1
    d2=p-2*p1+p2
    for key,a in [('smooth',sm),('spec31',S31),('full',A)]:
        out[key]=s/ell*(p+(a*d1-.5*x*(sm-1)*d2)/ell)
    # Keep the shifted mean unexpanded. Two resummations, identical through order 1/ell.
    mu=(D-A)/ell
    f,f1,f2=[pmf(m-i,mu) for i in range(3)]
    out['shift']=s/ell*(f-.5*mu*(sm-1)*(f-2*f1+f2)/ell)
    # Exponentiate the first two factorial cumulants up to a finite order.
    coef=np.ones_like(x)
    t=f.copy()
    from math import comb
    for j in range(1,6):
        coef*=(-.5*mu*(sm-1)/ell)/j
        t+=coef*sum(((-1)**i)*comb(2*j,i)*pmf(m-i,mu) for i in range(2*j+1))
    out['exp5']=s/ell*t
    return out
def chars():
    cor=sp.Correction()
    for q,i in [(3,1),(5,1),(7,3)]:
        c=sp.spectrum(q,[q],cor)[1][i]
        H=c*(q-2)**2/2
        beta=2/((q-1)*(q-2))
        chi=np.zeros(q,complex)
        chi[sp.generator(q)]=np.exp(-2j*np.pi*i*np.arange(q-1)/(q-1))
        yield q,chi[K%q],H,beta
def moments(ell):
    x=D/ell
    m=J-1
    for q,ch,H,beta in chars():
        for name,f,f0,I in [('one',np.ones_like(x),1,(m==0)*1.),('x',x,0,np.ones(len(m))),
                            ('exp',np.exp(-x),1,np.where(m==0,.5,-2.**(-m-1))),
                            ('xexp',x*np.exp(-x),0,(1-m)*2.**(-m-2))]:
            yield f'{q}_{name}',ell*ch*f,H*((m==0)*f0-beta*I)
def complexlist(a):
    return np.stack((a.real,a.imag),axis=-1).tolist()
def forecast(blocks,args):
    e=np.log(np.mean(np.asarray(blocks,dtype=float),axis=1))
    w=(1/e)/np.sum(1/e)
    raw={}
    for ell,u in zip(e,w):
        for key,v in models(ell,*args).items():raw[key]=raw.get(key,0)+v*u
    meta={}
    prob={}
    for key,v in raw.items():
        pos=np.maximum(0,v)
        mass=pos.sum(axis=1)
        prob[key]=pos/mass[:,None]
        meta[key]=dict(negative=(-np.minimum(0,v).sum(axis=1)).tolist(),mass=mass.tolist())
    return e,prob,meta
def freeze():
    DIR.mkdir(parents=True,exist_ok=True)
    args=(pair(),*corrections())
    files=['src20/'+s for s in ['batch28.py','gap28.cpp','mean25.py','mean25.cpp','spectrum.py']]
    blocks={}
    meta={}
    for b in BITS:
        blocks[b]=schedule(b)
        e,p,meta[b]=forecast(blocks[b],args)
        np.savez_compressed(DIR/f'pred{b}.npz',ell=e,**p)
        files.append(f'data/v28/pred{b}.npz')
    pack(DIR/'freeze.json',dict(blocks=blocks,mass=meta,forecast={n:complexlist(t) for n,f,t in moments(40.)},
        jumps=J.tolist(),sha256={f:digest(ROOT/f) for f in files},metrics=['total variation after clipping and normalizing','sum of squared errors','block mean and standard error of odd character moments, L=local midpoint log']))
def check():
    meta=read(DIR/'freeze.json')
    assert all(digest(ROOT/f)==g for f,g in meta['sha256'].items())
    return meta
def collect(workers=4):
    meta=check()
    for b in BITS:
        blocks=meta['blocks'][str(b)]
        rows=[]
        start=time.perf_counter()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for a in pool.map(count,blocks):
                rows.append(a)
                print(b,len(rows),int(a[0].sum()),round(time.perf_counter()-start,3),flush=True)
        np.savez_compressed(DIR/f'counts{b}.npz',hist=np.stack(rows),seconds=time.perf_counter()-start)
def evaluate():
    meta=check()
    for b in BITS:
        y=np.load(DIR/f'counts{b}.npz')
        h=y['hist'].astype(float)
        counts=h.sum(axis=0)
        total=int(counts[0].sum())
        truth=counts/total
        p=np.load(DIR/f'pred{b}.npz')
        tv={}; se={}
        for key in p.files:
            if key=='ell':continue
            err=truth-p[key]
            tv[key]=(.5*np.sum(abs(err),axis=1)).tolist()
            se[key]=np.sum(err**2,axis=1).tolist()
        obs={}
        for a,ell in zip(h,p['ell']):
            for key,z,t in moments(ell):
                obs.setdefault(key,[]).append(np.sum((a/a[0].sum())*z,axis=1))
        result={}
        for key,vals in obs.items():
            arr=np.array(vals)
            result[key]=dict(mean=complexlist(arr.mean(axis=0)),se=np.stack((arr.real.std(axis=0,ddof=1),arr.imag.std(axis=0,ddof=1)),axis=1).__truediv__(N**.5).tolist(),asymptotic=meta['forecast'][key])
        pack(DIR/f'result{b}.json',dict(primes=total,time=float(y['seconds']),largest=[int(D[np.nonzero(row)[0][-1]]) for row in counts],tv=tv,l2sq=se,moment=result,sha256=digest(DIR/f'counts{b}.npz')))
        print('bits',b,total,float(y['seconds']))
        for key,v in tv.items():print(key,np.round(v,6))
        for key,row in result.items():
            print(key,'obs',np.round(row['mean'],4).T,'pred',np.round(row['asymptotic'],4).T,'se',np.round(row['se'],4).T)
if __name__=='__main__':
    {'test':test,'freeze':freeze,'collect':collect,'eval':evaluate}[sys.argv[1]]()
