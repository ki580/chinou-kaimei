"""Multiplicative Fourier transform of the constant and residual. No observed A3 input."""
import math, numpy as np
from core import primes_le
from sympy.ntheory.residue_ntheory import primitive_root
from functools import lru_cache
# This is the universal product prod_{p>2}(1-1/(p-1)^2).
C2=0.6601618158468695739278121100145557784326
G=np.euler_gamma+math.log(2*math.pi)

@lru_cache(None)
def generator(p):
    g=int(primitive_root(p))
    a=np.empty(p-1,dtype=np.int64)
    a[0]=1
    for i in range(1,p-1):a[i]=a[i-1]*g%p
    assert len(set(a))==p-1
    return a

def mods(J):
    fact=[[] for _ in range(J+1)]
    for p in primes_le(J)[1:]:
        for j in range(p,J+1,p):
            fact[j].append(p)
    for q in range(3,J+1,2):
        if math.prod(fact[q])==q:
            yield q,fact[q]

def group(q,ps):
    shape=tuple(p-1 for p in ps)
    units=np.zeros(shape,dtype=np.int64)
    parity=np.zeros(shape,dtype=np.int8)
    prim=np.ones(shape,dtype=bool)
    for i,p in enumerate(ps):
        axis=[1]*len(ps)
        axis[i]=p-1
        mul=q//p * pow(q//p,-1,p)
        units+=mul*generator(p).reshape(axis)
        z=np.arange(p-1).reshape(axis)
        parity^=np.asarray(z%2,dtype=np.int8)
        prim&=z!=0
    units%=q
    return units,prim&(parity==1)

class Correction:
    """Precompute weights of log H, where H has absolutely convergent Euler product for p>=5."""
    def __init__(self,Y=300000):
        self.Y=Y
        self.p=np.asarray(primes_le(Y)[2:],dtype=np.int64)
        self.weights=[]
        for j in range(1,40):
            lim=Y if j<=3 else min(Y,max(19,math.ceil(2+10**(13/(j-1)))))
            p=self.p[:np.searchsorted(self.p,lim,side='right')].astype(float)
            self.weights.append((((-1.)**(j+1))*(p-2.)**(-j)-p**(-j))/j)

    def log_values(self,q):
        h=np.zeros(q,dtype=np.float64)
        a=self.p%q
        r=a
        for j,w in enumerate(self.weights):
            if j:r=(r[:len(w)]*a[:len(w)])%q
            h+=np.bincount(r,weights=w,minlength=q)
        return h

def spectrum(q,ps,cor):
    u,pr=group(q,ps)
    def barchi(n):return np.fft.fftn((u==n%q).astype(float))
    L0=np.fft.fftn(-(u/q-.5))
    L1=np.fft.fftn(np.pi/(2*q)/np.tan(np.pi*u/q))
    c3=barchi(3)
    D=L1*(1-.5*barchi(2))*(1+c3)*(1-c3/3)*np.exp(np.fft.fftn(cor.log_values(q)[u]))
    c=4*C2/math.prod((p-2)**2 for p in ps)*L0*D*pr
    z=np.fft.ifftn(c)*u.size
    assert np.max(abs(z.imag))<1.e-10
    a=np.zeros(q,dtype=np.float64)
    a[u]=z.real
    assert np.max(abs(a[1:]+a[:0:-1]))<2.e-10
    power=float(np.mean(a*a))
    assert abs(power-float(np.sum(abs(c)**2))*u.size/q)<1.e-10
    return a,c,pr,c3,power

def build(J,Y=300000):
    cor=Correction(Y)
    table={}
    powers={}
    vanish=[]
    for q,ps in mods(J):
        a,c,pr,c3,v=spectrum(q,ps,cor)
        table[q]=a
        powers[q]=v
        vanish.extend(abs(c[pr&(abs(1+c3)<1e-10)]))
    return table,powers,dict(modes=len(vanish),max_leak=float(max(vanish,default=0)))

def predict(k,table,bounds):
    k=np.asarray(k,dtype=np.int64)
    s=np.zeros(k.shape)
    qs=iter(sorted(table))
    q=next(qs,None)
    for j in bounds:
        while q is not None and q<=j:
            s+=table[q][k%q]
            q=next(qs,None)
        yield j,s.copy()
