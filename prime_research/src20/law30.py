"""V30. Predictions for the distance to the jth following prime, using no census."""
from moment30 import DIR, ROOT, DATA, read, digest, pack
import batch28 as b
import numpy as np, math, sys, scipy.linalg as la
from functools import lru_cache
from scipy.special import comb
from time import perf_counter
SIZES=(0,32768,8192,2048,580,266,164,120,96)
FILES=[DIR/f'm{r}_{h}.npy' for r,h in enumerate(SIZES) if r]
MAX=int(max(b.J))
def load():
    M=[np.ones(SIZES[1])]+[np.load(f) for f in FILES]
    K=[None]
    for j in range(1,len(M)):
        h=len(M[j])
        K.append(M[j]-sum(math.comb(j-1,i-1)*K[i][:h]*M[j-i][:h] for i in range(1,j)))
    return M,K
@lru_cache(None)
def prep():
    _,K=load()
    B=-K[2][:len(b.D)]/np.where(K[1][:len(b.D)]>0,K[1][:len(b.D)],1.)
    assert min(B)>=0
    return b.pair(),K[1][:len(b.D)],B,K
def quadrature(g):
    # Discrete measure with prescribed first 2*k moments, starting with mass = 1
    k=len(g)//2
    G,H=[np.array([[g[a+b+l] for a in range(k)] for b in range(k)]) for l in [0,1]]
    x=la.eigvalsh(H,G)
    w=np.linalg.solve(x[None,:]**np.arange(k)[:,None],g[:k])
    assert min(x)>0 and min(w)>0
    return x,w
# Ratios from the sieve, not from future prime data.
G=np.array([1.,1.,1.1228,1.3396,1.663,2.128])
X,Q=quadrature(G)
_n,_p=np.polynomial.legendre.leggauss(10)
Xtri=.75*(1+_n)
Qtri=.5*(1+_n)*_p
def expand(lg):
    # Ordinary power series exp(lg(z)); lg is indexed by degree, half-distance.
    f=np.zeros_like(lg)
    f[0]=np.exp(lg[0])
    der=lg*np.arange(MAX)[:,None]
    for k in range(1,MAX):
        f[k]=np.einsum('ij,ij->j',der[1:k+1],f[k-1::-1])/k
    return f[b.J-1]
def mixture(ell,M,B,x,w):
    # Sum w*M/(x*B)*log(1+x*B*(z-1)/ell), B = -kappa_2/M.
    lg=np.zeros((MAX,len(M)))
    for node,p in zip(x,w):
        rho=node*B/ell
        assert max(rho)<1
        lg[0]+=p*M/ell*np.log1p(-rho)/np.where(rho>0,rho,1.)
        cur=p*M/(ell*(1-rho))
        eta=rho/(rho-1)
        for i in range(1,MAX):
            lg[i]+=cur/i
            cur*=eta
    return lg
def addterm(lg,deg,c):
    for j in range(deg+1):
        lg[j]+=(-1)**(deg-j)*math.comb(deg,j)*c
def generate(ell,base=True):
    s,M,B,K=prep()
    if base:
        # Reproduce V28 (A from the independent interior moment dataset).
        A=b.D-M
        smooth=np.log(b.D)+b.sp.G
        old=b.models(ell,s,A,smooth,smooth)
        for name in ['geometric','HL','full','shift','exp5']:yield name,old[name]
    factor=s/ell
    mu=M/ell
    yield 'mean',factor*b.pmf((b.J-1)[:,None],mu)
    mono=mixture(ell,M,B,[1.],[1.])
    yield 'binom',factor*expand(mono)
    smooth=np.log(b.D)+b.sp.G-1
    yield 'smoothB',factor*expand(mixture(ell,M,smooth,X,Q))
    yield 'tri',factor*expand(mixture(ell,M,B,Xtri,Qtri))
    mix=mixture(ell,M,B,X,Q)
    yield 'quad',factor*expand(mix)
    lg=np.zeros_like(mix)
    addterm(lg,1,mu)
    for j in range(2,9):
        n=min(len(M),len(K[j]))
        c0=mu*(-B/ell)**(j-1)*np.sum(Q*X**(j-1))/j
        c=c0.copy()
        c[:n]=K[j][:n]/(math.factorial(j)*ell**j)
        addterm(lg,j,c)
        yield 't'+str(j),factor*expand(lg)
        if j>2:
            addterm(mix,j,c-c0)
            if j in [3,4,6,8]: yield 'q'+str(j),factor*expand(mix)
def normalize(p):
    pos=p.clip(min=0)
    return pos/pos.sum(axis=1,keepdims=True)
def predict(logs,base=True):
    raw={}
    for e,w in zip(logs,(1/logs)/np.sum(1/logs)):
        for name,v in generate(e,base):
            raw[name]=raw.get(name,0)+v*w
    return raw
def dev():
    for bits in b.BITS:
        t=perf_counter()
        hist=np.load(b.DIR/f'counts{bits}.npz')['hist'].sum(axis=0)
        ell=np.load(b.DIR/f'pred{bits}.npz')['ell']
        pred=predict(ell)
        print('bits',bits,'s',perf_counter()-t,'jumps',b.J)
        for key,a in pred.items():
            p=normalize(a)
            print(key,'%.3g'%max(abs(1-a.sum(axis=1))),'%.2g'%(-a.clip(max=0).sum(axis=1).max()),np.round(1e5*np.abs(p-normalize(hist)).sum(axis=1)*.5,2))
        split=np.load(b.DIR/f'counts{bits}.npz')['hist']
        print('2 halves noise',np.round(1e5*np.abs(normalize(split[::2].sum(axis=0))-normalize(split[1::2].sum(axis=0))).sum(axis=1)*.25,2))
if __name__=='__main__':dev()
