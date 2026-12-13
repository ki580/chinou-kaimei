"""V29. Exact arithmetic measurement of word and length predictions in fresh slices."""
from plan import ROOT,DATA,randgen,pack,read,digest
import numpy as np, math, sys, time
from law29 import Q,S,U,lib,predict,constants
from concurrent.futures import ThreadPoolExecutor
DIR=DATA/'v29'
N=16
W=1<<32
BITS=(48,55,59)
OFF=np.cumsum([0]+[len(U(q))**4 for q in Q])
def blocks(b):
    step=(1<<b)//N
    rng=randgen('eval','29/words',b)
    return [(x,x+W) for x in [(1<<b)+i*step+rng.randrange(step-W-8192) for i in range(N)]]
def getell(z):
    return math.log(sum(z)/2)
def count(z):
    lo,hi=z
    h=np.zeros((4,OFF[-1]),float)
    gaps=np.zeros((3,4097),np.uint64)
    ret=lib().word29(lo,hi,getell(z),h.ctypes.data,gaps.ctypes.data)
    assert ret==0,ret
    totals=np.stack([h[:,i:j].sum(axis=1) for i,j in zip(OFF[:-1],OFF[1:])])
    assert np.max(np.ptp(totals,axis=0))<=1e-10*totals[0,0],np.ptp(totals,axis=0)
    assert np.all(gaps.sum(axis=1)==totals[0,0]) and np.all(gaps[:,0]==0)
    return h,gaps
def test():
    from sympy import primerange
    from law29 import wheel
    for x in [13,17,20,10**9+1,10**15-235]:
        z=x,x+20000
        h,gaps=count(z)
        p=np.fromiter(primerange(x,z[1]+8192),np.int64)
        n=np.count_nonzero(p<z[1])
        d=np.stack([p[j:j+n]-p[j-1:j+n-1] for j in range(1,4)])
        for v,u in zip(gaps,np.cumsum(d,axis=0)):
            assert np.all(v==np.bincount(u//2,minlength=4097))
        for q,i,j in zip(Q,OFF[:-1],OFF[1:]):
            r=np.searchsorted(U(q),p%q)
            idx=sum(r[k:k+n]*len(U(q))**(3-k) for k in range(4))
            for k,s in enumerate(S):
                ref=np.bincount(idx,np.exp(-np.asarray(s)@d/getell(z)),minlength=j-i)
                assert abs(h[k,i:j]-ref).max()<1e-8
    # Independent brute force enumeration of the first transitions on wheel {2,3,5}
    from law29 import wheelbase
    for q in [3,4,5,9]:
        period,pos,ds=wheelbase(q,5)
        n,m=len(pos),len(U(q))
        for s in S:
            ell=33.3
            z=period/(n*ell)
            gap=((pos.astype(float)[None,:]-pos[:,None]-1)%period)+1
            t=np.arange(n)
            ind=(t[None,:]-t[:,None]-1)%n
            mat=[]
            for a in s:
                mat.append(z*(1-z)**ind*np.exp(-a*gap/ell)/(1-(1-z)**n*math.exp(-a*period/ell)))
            enc=np.eye(m)[ds]
            ref=np.einsum('ia,ij,jb,jk,kc,kl,ld->abcd',enc,*[u for x in mat for u in (x,enc)],optimize=True).ravel()/n
            assert np.max(abs(ref-wheel(q,s,ell,5)))<1e-12
    print('word29 tests ok')
def forecast(b):
    blocks_b=blocks(b)
    ell=np.array([getell(z) for z in blocks_b])
    res={}
    start=time.perf_counter()
    for i,e in enumerate(ell):
        for q,lo,hi in zip(Q,OFF[:-1],OFF[1:]):
            for k,s in enumerate(S):
                for key,a in predict(q,s,e).items():
                    if key not in res:res[key]=np.zeros((4,OFF[-1]))
                    res[key][k,lo:hi]+=a/e
        print(b,i+1,round(time.perf_counter()-start,2),flush=True)
    for a in res.values():a/=(1/ell).sum()
    np.savez_compressed(DIR/f'pred{b}.npz',**res,ell=ell)
def freeze():
    DIR.mkdir(exist_ok=True,parents=True)
    files=['src20/'+n for n in ['batch29.py','word29.cpp','law29.py','spectrum.py']]
    for b in BITS:
        forecast(b)
        files.append(f'data/v29/pred{b}.npz')
    pack(DIR/'freeze.json',dict(blocks={b:blocks(b) for b in BITS},q=Q,s=S,
       constants={q:constants(q).tolist() for q in Q},sha256={f:digest(ROOT/f) for f in files},
       scores=['half sum of absolute errors raw, without clipping', 'sum of squared errors', 'signed negative mass', 'j=1,2,3 mod5 same residue vs formulas 2166 and 2167']))
def check():
    m=read(DIR/'freeze.json')
    assert all(digest(ROOT/f)==g for f,g in m['sha256'].items())
    return m
def collect():
    m=check()
    for b in BITS:
        start=time.perf_counter()
        h=[];g=[]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for v,r in pool.map(count,m['blocks'][str(b)]):
                h.append(v);g.append(r)
                print(b,len(h),int(r[0].sum()),round(time.perf_counter()-start,3),flush=True)
        np.savez_compressed(DIR/f'obs{b}.npz',h=np.stack(h),g=np.stack(g),seconds=time.perf_counter()-start)
def mod5(h,e):
    from law29 import sq,dd
    a=5*(dd%5==0)*sq(5)-sq(1)
    obs=h[:,:,::5].sum(axis=2)/h.sum(axis=2)
    main=np.stack([.25+.375*np.log(5/(2*np.pi*e))/e,.25-.375/e,.25-.1875/e],axis=1)
    x=dd[None,:]/e[:,None]
    fine=.25+.25*np.stack([(a*np.exp(-x)*x**r/math.factorial(r)).sum(axis=1)/e for r in range(3)],axis=1)
    return {k:dict(mean=z.mean(axis=0).tolist(),se=(z.std(axis=0,ddof=1)/len(e)**.5).tolist()) for k,z in dict(obs=obs,main=main,finite=fine,diff_main=obs-main,diff_finite=obs-fine).items()}
def evaluate():
    meta=check()
    for b in BITS:
        ob=np.load(DIR/f'obs{b}.npz')
        g=ob['g']
        n=int(g[:,0,:].sum())
        h=ob['h'].sum(axis=0)/n
        p=np.load(DIR/f'pred{b}.npz')
        scores={}
        print(b,n,ob['seconds'])
        for key in p.files:
            if key=='ell':continue
            a=p[key]
            out={}
            for r in (2,3,4):
                tv=[]; se=[]; neg=[]
                for q,i,j in zip(Q,OFF[:-1],OFF[1:]):
                    def proj(x):return x[:,i:j].reshape((4,len(U(q))**r,-1)).sum(axis=2)
                    z=proj(a);diff=z-proj(h)
                    tv.append(.5*abs(diff).sum(axis=1))
                    se.append((diff**2).sum(axis=1))
                    neg.append(np.maximum(-z,0).sum(axis=1))
                out[r]=dict(tv=np.array(tv).tolist(),err2=np.array(se).tolist(),negative=np.array(neg).tolist())
            scores[key]=out
            print(key,'4',np.round(np.array(tv)[:,0],6),'S1',np.round(np.array(tv)[:,1],6))
        m5=mod5(g,p['ell'])
        print(m5)
        pack(DIR/f'result{b}.json',dict(scores=scores,primes=n,time=float(ob['seconds']),mod5=m5,sha256=digest(DIR/f'obs{b}.npz')))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        dict(freeze=freeze,collect=collect,test=test,eval=evaluate)[arg]()
