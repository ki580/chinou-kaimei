"""Factorial moments of the interior at even offsets. No prime census input."""
import sys,os,math,time,itertools,ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np, mpmath as mp
from sympy import mobius
from plan import ROOT,DATA,read,pack,digest
from core import primes_le
from spectrum import C2
DIR=DATA/'v30'
@lru_cache(None)
def tail():
    # F_r = product over p>7 of (1-r/p)/(1-1/p)^r
    with mp.workdps(110):
        ps=primes_le(1000)
        t={k:mp.log(mp.zeta(k))+mp.fsum(mp.log1p(-mp.mpf(p)**(-k)) for p in ps) for k in range(2,30)}
        z={k:mp.fsum(int(mobius(j))*t[k*j]/j for j in range(1,29//k+1)) for k in range(2,30)}
        return {r:mp.nstr(mp.fprod((1-mp.mpf(r)/p)/(1-mp.mpf(1)/p)**r for p in ps if p>7)*mp.exp(mp.fsum((r-r**k)*z[k]/k for k in range(2,30))),46) for r in range(2,11)}
def scale(r):
    return (2**(r-1)*math.factorial(r-2)*float(tail()[r])*
            math.prod(p**(r-1)/(p-1)**r for p in [3,5,7]))
def sigma(ks):
    ks=np.asarray(ks)
    s=np.full(len(ks),2*C2)
    for p in primes_le(int(max(ks)))[1:]:s[ks%p==0]*=(p-1)/(p-2)
    return s
def direct(k,r):
    # Independent brute force using number of distinct residues for all small primes.
    with mp.workdps(60):
        ps=primes_le(max(k,7))
        S=mp.mpf(tail()[r])/mp.fprod((1-mp.mpf(r)/p)/(1-mp.mpf(1)/p)**r for p in ps if p>7)
        S*=math.factorial(r-2)*mp.fprod(mp.mpf(p)**(r-1)/(p-1)**r for p in ps)
        acc=0
        for tup in itertools.combinations(range(1,k),r-2):
            pts=(0,k,*tup)
            acc+=math.prod(p-len({(2*i)%p for i in pts}) for p in ps)
        return float(acc*S)
@lru_cache(None)
def kernel():
    f=ct.CDLL(str(ROOT/'lab'/('moment30.dll' if os.name=='nt' else 'moment30.so'))).moment30
    f.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
    f.restype=ct.c_int
    return f
def raw(ks,r):
    a=np.ascontiguousarray(ks,dtype=np.int32)
    b=np.zeros(len(a))
    assert kernel()(r,len(a),a.ctypes.data,b.ctypes.data)==0
    return b*scale(r)
def test():
    from mean25 import fast
    for r in range(3,11):
        ks=np.arange(1,20 if r>6 else 31)
        a=raw(ks,r)
        b=np.array([direct(int(k),r) for k in ks])
        err=max(abs(a-b)/(1+b))
        print(r,err,flush=True)
        assert err<5e-14
    ks=np.r_[1:2049,4200,9931,84000]
    assert max(abs(sigma(ks)-np.array([direct(int(k),2) for k in ks]))/sigma(ks))<2e-14
    x=raw(ks,3)/sigma(ks)
    y=fast(2*ks,read(DATA/'v25/freeze.json')['B'])
    print('vs mean25',max(abs(x-y)/(1+y)),flush=True)
    assert max(abs(x-y)/(1+y))<4e-13
def calc(r,h,workers):
    ks=np.arange(1,h+1)
    scale(r)
    start=time.perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        m=np.zeros(h)
        for k,y in zip([ks[i::workers] for i in range(workers)],pool.map(lambda k:raw(k,r),[ks[i::workers] for i in range(workers)])):
            m[k-1]=y
    print('r',r,'k',h,'last',m[-1],'seconds',time.perf_counter()-start,flush=True)
    return m/sigma(ks)
def main():
    if sys.argv[1]=='test':return test()
    DIR.mkdir(parents=True,exist_ok=True)
    print(tail(),flush=True)
    for s in sys.argv[2:]:
        r,h=map(int,s.split('/'))
        y=calc(r,h,int(sys.argv[1]))
        np.save(DIR/f'm{r-2}_{h}.npy',y)
if __name__=='__main__':main()
