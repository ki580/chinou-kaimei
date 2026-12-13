"""Independent arithmetic construction of the terms of (2140), (2162), (2163).
All laws refer to an observation with a fixed local log ell, including the transform.
"""
from core import primes_le
from spectrum import C2
from functools import lru_cache
import math, numpy as np
from scipy.special import digamma, gammaln
from scipy.signal import residue, lfilter
from scipy.integrate import quad
from sympy.ntheory.residue_ntheory import primitive_root
from plan import ROOT
import os,ctypes as ct
Q=(3,4,5,7,9,11)
S=((0.,0.,0.),(1.,1.,1.),(.5,0.,2.),(1.,0.,0.))
ND=4096
Y=2000000
dd=np.arange(1,ND+1)
def lib():
    dll=ct.CDLL(str(ROOT/'lab'/('word29.dll' if os.name=='nt' else 'word29.so')))
    dll.wheel29.argtypes=[ct.c_uint,ct.c_uint,ct.c_uint,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p]
    dll.wheel29.restype=ct.c_int
    dll.word29.argtypes=[ct.c_uint64,ct.c_uint64,ct.c_double,ct.c_void_p,ct.c_void_p]
    dll.word29.restype=ct.c_int
    return dll
@lru_cache(None)
def U(q):
    return np.asarray([x for x in range(1,q) if math.gcd(x,q)==1])
@lru_cache(None)
def sq(q):
    a=np.full(ND,C2)
    if q%2:
        a[::2]=0.
        a*=2.
    for p in primes_le(ND)[1:]:
        if q%p==0:
            a/=1.-(p-1.)**-2
        else:a[p-1::p]*=(p-1)/(p-2)
    return a
@lru_cache(None)
def constants(q):
    # All tested moduli are prime powers; their quotients have cyclic unit groups.
    primes=np.asarray(primes_le(Y))
    p=next(i for i in primes_le(q) if q%i==0)
    phi=len(U(q))
    out=np.full(q, .5)
    out[0]+=phi/2*(math.log(q/(2*math.pi))-math.log(p)/(p-1))
    b=p
    while b<=q:
        m=len(U(b))
        a=q//b
        out[a*U(b)]-=phi/2/m*math.log(p)
        if m>1:
            g=int(primitive_root(b))
            bs=np.array([pow(g,i,b) for i in range(m)])
            pr=primes[primes!=p]
            idx=pr%b
            weight=(pr-1.)**-2
            for k in range(1,m,2):
                chi=np.zeros(b,complex)
                chi[bs]=np.exp(2j*np.pi*k*np.arange(m)/m)
                l0= -np.dot(bs,chi[bs])/b
                l1= -np.dot(digamma(bs/b),chi[bs])/b
                e=np.prod(1-weight*(1-chi[idx])**2)
                out[bs*a]+=q/m*(l0*l1*e*chi[bs].conj()).real
        b*=p
    return out
@lru_cache(None)
def cf(s):
    rates=1+np.asarray(s)
    k=len(rates)
    if len(set(s))==1:
        r=rates[0]
        return tuple((r**k, -r, k-1) for _ in [0])
    c,p,_=residue([np.prod(rates)],np.poly(-rates))
    return tuple((c[j].real,p[j].real,sum(abs(x-p[j])<1e-5 for x in p[:j])) for j in range(k))
@lru_cache(256)
def kernel(s,ell):
    x=dd/ell
    f=sum(c*np.exp(p*x+j*np.log(x)-gammaln(1+j)) for c,p,j in cf(s))
    h=np.zeros(ND)
    h[0]=ell
    for a in s:
        r=(1-1/ell)*math.exp(-a/ell)
        h=lfilter([1-r],[1.,-r],h)
    if len(s)>1:h=np.r_[np.zeros(len(s)-1),h[:1-len(s)]]
    assert abs(h.sum()-ell)<1e-8
    assert f.min()>-1e-7 and abs(f.sum()-ell)<2.1
    return f,h
@lru_cache(None)
def limits(s):
    rates=1+np.array(s)
    if len(s)==1:return rates[0],-rates[0]*np.log(rates[0])
    return 0.,quad(lambda t: np.prod(rates/(rates+t)),0.,np.inf)[0]
def contribution(q,s,ell,t,mode):
    u=U(q)
    phi=len(u)
    if mode=='smooth':
        f0,J=limits(s)
        c=constants(q)*f0
        c[0]-=.5*phi*(f0*math.log(ell)+J)
    else:
        w=kernel(s,ell)[mode=='discrete']
        c=q*np.bincount(dd%q,weights=sq(q)*w,minlength=q)-w.sum()
    mat=c[(u[None,:]-u[:,None])%q]
    return (mat-t[0]*mat.mean(axis=0,keepdims=True)-t[-1]*mat.mean(axis=1,keepdims=True)+t[0]*t[-1]*mat.mean())/ell
@lru_cache(None)
def wheelbase(q,z):
    period=math.lcm(q,math.prod(primes_le(z)))
    x=np.arange(period,dtype=np.uint32)
    r=x[np.gcd(x,period)==1]
    digits=np.searchsorted(U(q),r%q).astype(np.uint32)
    return period,r,digits
def wheel(q,s,ell,z=13):
    period,r,dig=wheelbase(q,z)
    u=np.array(s,dtype=float)
    h=np.zeros(len(U(q))**4)
    code=lib().wheel29(len(r),period,len(U(q)),r.ctypes.data,dig.ctypes.data,ell,u.ctypes.data,h.ctypes.data)
    assert code==0 and (any(s) or abs(h.sum()-1)<1e-10),code
    return h
def predict(q,s,ell):
    m=len(U(q))
    t=1/(1+np.asarray(s))
    t0=1/(1+ell*np.expm1(np.asarray(s)/ell))
    base=np.prod(t)/m**4
    disc=np.prod(t0)/m**4
    edge=.5*np.sum(np.asarray(s)**2*t)/ell
    out={'indep':np.full(m**4,base)}
    for mode in ('smooth','finite','discrete'):
        adds=[]
        prods=np.ones((m,)*4)
        adj=prods.copy()
        for i in range(3):
            for j in range(i+1,4):
                a=contribution(q,s[i:j],ell,(t0 if mode=='discrete' else t)[i:j],mode)
                mat=a.reshape(tuple(m if k in [i,j] else 1 for k in range(4)))
                adds.append(mat)
                prods*=1+mat
                if j==i+1:adj*=1+mat
        out[mode]=(disc*(1+sum(adds)) if mode=='discrete' else base*(1-edge+sum(adds))).ravel()
        if mode=='discrete':
            out['adjonly']=(disc*adj).ravel()
            out['product']=(disc*prods).ravel()
    out['wheelq']=wheel(q,s,ell,2)
    out['wheel13']=wheel(q,s,ell,13)
    for k,v in out.items():
        if not any(s):
            if k=='product':v/=v.sum()
            assert abs(v.sum()-1)<1e-8,(k,v.sum())
    return out
