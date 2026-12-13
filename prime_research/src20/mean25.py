"""Fixed endpoints. Require the local DLL/SO, or run only the high-precision product."""
from plan import ROOT,DATA,digest,read,pack,randgen
from core import primes_le
import mpmath as mp
from sympy import mobius,primorial
import ctypes as ct, time, os, math, sys
import numpy as np
DIR=DATA/'v25'
def base():
    # log B via sum of log(1-3/p)-log(1-1/p)-log(1-2/p) for p>1000.
    with mp.workdps(100):
        ps=primes_le(1000)
        small=mp.fprod(mp.mpf(p)*(p-3)/((p-1)*(p-2)) for p in ps if p>3)
        table={t:mp.log(mp.zeta(t))+mp.fsum(mp.log1p(-mp.mpf(p)**(-t)) for p in ps) for t in range(2,23)}
        large=mp.fsum((1+2**k-3**k)*mp.fsum(int(mobius(j))*table[j*k]/j for j in range(1,22//k+1))/k for k in range(2,23))
        return mp.nstr(small*mp.exp(large),50)
def direct(h,B):
    # Independent local computation, no factor splitting. Only for small h.
    with mp.workdps(62):
        s=mp.mpf(0)
        ps=primes_le(h)
        tail=mp.mpf(B)/mp.fprod(mp.mpf(p)*(p-3)/((p-1)*(p-2)) for p in ps if p>3)
        if h<3:return 0.
        for a in range(1,h):
            num=den=1
            for p in ps:
                nu=len({0,h%p})
                nu2=len({0,h%p,a%p})
                num*=(p-nu2)*p
                den*=(p-1)*(p-nu)
                if not num:break
            s+=mp.mpf(num)/den
        return float(s*tail)
def fast(hs,B):
    lib=ct.CDLL(str(ROOT/'lab'/('mean25.dll' if os.name=='nt' else 'mean25.so')))
    fun=lib.ratios25
    ptr=ct.c_void_p
    fun.argtypes=[ptr,ct.c_int,ct.c_double,ptr]
    fun.restype=ct.c_int
    h=np.ascontiguousarray(hs,dtype=np.int32)
    out=np.empty(len(h))
    assert fun(h.ctypes.data,len(h),float(B),out.ctypes.data)==0
    return out
def dataset():
    sets={'all':list(range(2,20001,2)),
          'two':[2**i for i in range(15,27)],
          'six':[3*2**i for i in range(13,25)],
          'many':[int(primorial(j)) for j in (6,7,8)],
          'two_primes':[2*p for p in [10007, 104729, 1299709, 15485863, 32452843]]}
    for b,n in [(15,256),(19,192),(23,72),(25,28)]:
        sets[f'rand{b}']=sorted(randgen('eval','25/h',b).sample(range(1<<b,2<<b,2),n))
    return sets
def freeze():
    rec=dict(sets=dataset(),B=base(),src={p:digest(ROOT/p) for p in ('src20/mean25.cpp','src20/mean25.py')},
            predictions=['h','h-log h'],observed='A3/Sigma',measure='MAE for each set. Check if deficit ever has wrong sign; max & min residual.')
    pack(DIR/'freeze.json',rec)
def test():
    B=base()
    hs=list(range(2,614,2))
    u=fast(hs,B)
    s=sorted([(abs(float(v)-direct(h,B)),h) for v,h in zip(u,hs)])
    print(B,s[-1],flush=True)
    assert s[-1][0]<2.e-11
def main():
    rec=read(DIR/'freeze.json')
    assert all(digest(ROOT/f)==x for f,x in rec['src'].items())
    names=rec['sets']
    h=np.array(sorted(set(sum(list(names.values()),[]))))
    start=time.perf_counter()
    u=fast(h,rec['B'])
    dt=time.perf_counter()-start
    rows={int(a):float(v) for a,v in zip(h,u)}
    pack(DIR/'eval.json',rows)
    results={}
    for name,A in names.items():
        s=np.array([rows[a] for a in A])-A
        t=s+np.log(A)
        q=s/np.log(A)
        r=dict(n=len(A),positive=int(np.sum(s>=0)),mae=float(np.mean(abs(s))),new=float(np.mean(abs(t))),
            mean_res=float(np.mean(t)),res_sd=float(np.std(t)),low=[A[t.argmin()],float(t.min())],
            high=[A[t.argmax()],float(t.max())],coeff=[float(q.min()),float(q.mean()),float(q.max())])
        print(name,r,flush=True)
        results[name]=r
    pack(DIR/'summary.json',dict(groups=results,seconds=dt,digest=digest(DIR/'eval.json')))
    print('seconds',dt,flush=True)
if __name__=='__main__':{'test':test,'freeze':freeze,'eval':main}[sys.argv[1]]()
