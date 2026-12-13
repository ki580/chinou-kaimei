"""Finite falsification checks for note 25. NumPy and Python only.

No search over primes or training. All intervals are half-open. In the bilinear
test a smooth bump equal to 1 on [1,4] can be used.  The sinc matrix integrates
the exact trigonometric polynomial on [alpha-1/H,alpha+1/H], up to roundoff.
"""
from __future__ import annotations
from pathlib import Path
import math, itertools, json
from fractions import Fraction
import numpy as np
from numpy import pi

ROOT=Path(__file__).resolve().parents[1]

def direct(M,N,q,A,T):
    X=M*N
    return sum(1 for m,n,r,s in itertools.product(range(M,2*M),range(N,2*N),
                                                    range(M,2*M),range(N,2*N))
               if (m-r)%q==0 and (s-n)%q==0 and abs(m-r)*A<=M
               and abs(m*n-r*s)*T<=X)

def condensed(M,N,q,A,T):
    # Count (208) via the signed determinant equation for each m'=r,k,d
    # independently of m,n. At k=0, count the diagonal strip directly.
    X=M*N
    c0=sum(N+2*sum(N-q*j for j in range(1,min((N-1)//q,X//(q*T*r))+1))
            for r in range(M,2*M))
    total=c0
    B=X//(q*T)
    for r in range(M,2*M):
        K=M//(q*A)
        for k in range(-K,K+1):
            if not k or not M<=r-q*k<2*M: continue
            g=math.gcd(k,r)
            size=r//g
            inv=pow(k//g,-1,size)
            cnt=0
            for D in range(-(B//g),B//g+1):
                d=D*g
                n0=N+(inv*D-N)%size
                for n in range(n0,2*N,size):
                    j=(k*n-d)//r
                    assert k*n-r*j==d
                    cnt+=int(N<=n-q*j<2*N)
            assert cnt<=(2*(B//g)+1)*(1+N//size)
            total+=cnt
    return total

def check_grid():
    worst=(0,None)
    tested=summed=0
    for M in range(1,10):
        for N in sorted(set((M,M+1,2*M+1))):
            for q in range(1,6):
                for A,T in [(1,1),(1,3),(1,13),(1,49),(2,2),(2,7),(3,30),(4,99)]:
                    X=M*N
                    c=direct(M,N,q,A,T)
                    r=condensed(M,N,q,A,T)
                    assert c==r,(M,N,q,A,T,c,r)
                    # For width constants 1 and support [M,2M),[N,2N):
                    # k=0 contributes <= X(1+2N/qT).
                    # For each |k|>=1 sum (2B/g+1)(1+Ng/M)
                    # <=2N/M sum (2B+g) <=2N(2B+2tau(k)).
                    # This gives an explicit, intentionally loose, integer bound.
                    K=M//(q*A)
                    ub=X*(1+2*N/(q*T))+8*N*K*(X/(q*T)+1+math.log(max(K,1)))
                    assert r<=ub+1e-10
                    theory=X*(1+N/(q*T)+math.log(2*X)/(q*A)*(1+X/(q*T)))
                    worst=max(worst,(r/theory,(M,N,q,A,T,c)))
                    tested+=1
                    summed+=c
    return dict(cases=tested,sum_counts=summed,largest_ratio_209=worst)

class Bilinear:
    def __init__(self,M,N,H,alpha):
        self.M,self.N,self.H,self.alpha=M,N,H,alpha
        self.m=np.arange(M,2*M)
        self.n=np.arange(N,2*N)
        self.d=self.m[:,None]*self.n[None,:]-M*N
        self.length=int(self.d.max())+1
        size=1<<(2*self.length-1).bit_length()
        self.size=size
        v=np.minimum(np.arange(size),size-np.arange(size))
        self.k=np.fft.fft((2/H)*np.sinc(2*v/H)).real
        self.root=np.exp(2j*pi*alpha*np.arange(self.length))
    def gram(self,a,b):
        z=np.zeros(self.size,dtype=complex)
        g=a[:,None]*b[None,:]
        np.add.at(z,self.d.ravel(),g.ravel())
        z[:self.length]*=self.root
        y=np.fft.ifft(np.fft.fft(z)*self.k)
        c=y[:self.length]*self.root.conj()
        return float(np.real(np.vdot(z[:self.length],y[:self.length]))),c[self.d]
    def small_check(self,a,b):
        d=self.d.flatten()
        dt=d[:,None]-d[None,:]
        z=(a[:,None]*b[None,:]).flatten()*self.root[d]
        ans=np.vdot(z, ((2/self.H)*np.sinc(2*dt/self.H))@z)
        assert abs(self.gram(a,b)[0]-ans)<1e-9*(1+abs(ans))
    def ascend(self,a,b,its=20):
        # Parallel phase ascent, retaining the best value. No bound claimed.
        prev=best=0.
        for step in range(its+1):
            v,w=self.gram(a,b)
            assert v+1e-8*(1+prev)>=prev
            prev=v
            best=max(v,best)
            if step%2: b=np.exp(1j*np.angle((w*a[:,None].conj()).sum(axis=0)))
            else: a=np.exp(1j*np.angle((w*b[None,:].conj()).sum(axis=1)))
        return best

def scan():
    rng=np.random.default_rng(250206)
    panel=[]
    for M,N in [(6,9),(14,16),(27,29),(40,70),(98,101)]:
        X=M*N
        for den in (1,2,5,8):
            for power in (0.34,0.59,0.81,1):
                H=min(X,math.ceil(10*X**power))
                if H<9: continue
                lam=math.sqrt(1/H)/den
                if lam*H<5: lam=5/H
                alpha=float(Fraction(1,den)%1)+lam
                op=Bilinear(M,N,H,alpha)
                ref=X*(den*lam+1/M+1/H+1/(den*lam*H))
                v=[]
                for w in (0,1.3,2.1,3.2,None):
                    if w is None:
                        a=np.exp(2j*pi*rng.random(M))
                        b=np.exp(2j*pi*rng.random(N))
                    else:
                        t=2*pi*lam*X*w
                        a=op.m**complex(0,-t)
                        b=op.n**complex(0,-t)
                    if M<7: op.small_check(a,b)
                    v.append(op.ascend(a,b))
                panel.append(dict(M=M,N=N,H=H,q=den,lambda_abs=lam,largest=max(v),
                                  ratio_to_204=max(v)/ref))
    return panel

def stationary():
    ans=[]
    for M in [12,24,48,96,192,384,768]:
        X=M*M
        t=X**0.30
        H=X
        A=H*t/X
        if A<5: continue
        op=Bilinear(M,M,H,t/X)
        a=op.m**complex(0,-4*pi*t)
        v,_=op.gram(a,a)
        ans.append(dict(M=M,A=A,H=H,T=t,scaled=A*v/X,limit=4*math.log(2)**2))
    return ans
if __name__=='__main__':
    grid=check_grid()
    panel=scan()
    test=stationary()
    out=dict(grid=grid,phase_search=panel,chirp=test)
    path=ROOT/'data/band.json'
    path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
    print(grid)
    print(len(panel),max(panel,key=lambda x:x['ratio_to_204']))
    print(test)
