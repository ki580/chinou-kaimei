"""Small exact model of chapters 381-387. Python + C++. Sizes are intentionally bounded."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import ctypes as ct, math, os, sys
import numpy as np
from flint import nmod_poly, fmpz

lib=ct.CDLL(str(Path("lab/fold21." + ("dll" if os.name=="nt" else "so")).resolve()))
I=ct.c_int
u8=np.ctypeslib.ndpointer(dtype=np.uint8,flags="C_CONTIGUOUS")
i32=np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
lib.fold21.argtypes=[I,I,I,I,I,i32,I,i32,u8,u8,u8,u8,u8]
lib.fold21.restype=ct.c_longlong
lib.decode21.argtypes=[I,I,I,I,u8,u8,u8,u8,u8,u8]
lib.decode21.restype=None

def primearray(end):
    a=np.ones(end,bool);a[:2]=False
    for i in range(2, math.isqrt(end-1)+1):
        if a[i]:a[i*i::i]=False
    return a

class Field:
    """GF(256), primitive element 2 modulo 0x11d."""
    def __init__(self,width,J):
        assert 1<=width<=255 and 2<=J<=256
        self.width=width;self.J=J
        G=[1]
        for i in range(254):
            t=2*G[-1];G.append(t^0x11d if t>=256 else t)
        assert len(set(G))==255
        self.M=np.zeros((256,256),np.uint8)
        self.inv=np.zeros(256,np.uint8)
        t=np.arange(255)
        self.M[np.ix_(G,G)]=np.array(G)[(t[:,None]+t)%255]
        self.inv[G]=np.array(G)[-t%255]
        self.pw=np.array(G,np.uint8)[np.outer(np.arange(width),np.arange(J))%255]
    def decode(self,s,d=None):
        D,J=s.shape
        ok=np.zeros(D,np.uint8)
        a=np.zeros((self.width,D),np.uint8)
        lib.decode21(D,self.width,J,d or J,s,self.pw,self.M,self.inv,ok,a)
        return ok.astype(bool),a
    def direct(self,a):
        return np.bitwise_xor.reduce(self.pw[np.nonzero(a)[0]],axis=0,initial=0) if a.ndim==1 else self.project(a)
    def project(self,a):
        d=a.shape[1]
        s=np.zeros((d,self.J),np.uint8)
        for b,v in enumerate(a):
            s[v!=0]^=self.pw[b]
        return s

def terms(l,N):
    # Reduced primitive forms with positive middle coefficient; for the principal form remove axes.
    for a in range(1,math.isqrt(l//3)+1):
        for b in range(1,a+1):
            m=4*a
            if (b*b+l)%m or (b*b+l)//m<a:continue
            for yzero in ([False,True] if a!=1 else [False]):
                Xmax=math.isqrt(m*N-1)
                Ymax=math.isqrt((m*N-1)//l)
                xx=np.arange(1 if (a==1 or yzero) else -Xmax,Xmax+1,dtype=np.int64)
                yy=np.arange(1,Ymax+1,dtype=np.int64) if not yzero else np.array([0])
                for j in range(m):
                    y=yy[yy%m==j]
                    if not len(y):continue
                    for i in range((b*j)%(2*a),m,2*a):
                        x=xx[xx%m==i]
                        if not len(x):continue
                        carry=(i*i%m+(l*j*j)%m)//m
                        u=x*x//m;w=l*y*y//m+carry
                        w=w[w<N]
                        if len(w):yield (a,b,j,i,yzero),u.astype(np.int32),w.astype(np.int32)

def fold(l,D,B,K,ff):
    F=B//K; N=D*B
    s=np.zeros((D,ff.J),np.uint8)
    bad=np.zeros_like(s)
    direct=np.zeros((B+F,D),np.uint8)
    nterms=pairs=0
    for spec,u,w in terms(l,N):
        nterms+=1
        pairs+=lib.fold21(D,B,K,ff.J,len(u),u,len(w),w,ff.pw,ff.M,s,bad,direct)
    assert np.array_equal(s,ff.project(direct))
    return s,bad,direct,nterms,pairs

def active_values(z,p):
    return np.array([1 if pow(i,(p-1)//2,p)==1 else 0 for i in range(p)])[np.arange(z)%p].astype(bool)

def progression(D,start,end,P,t,q):
    """First D coefficients of the sum of periodic fractions, with an independent dense cross-check.
    Keep through degree t in the inclusion/exclusion, individually mark all positions with >t hits.
    """
    B=end-start
    M=(end*D-1)
    omega=np.zeros(D*B,np.uint8)
    for p in P: omega[(-start*D)%p::p]+=1
    exception=omega.reshape(B,D).max(axis=0)>t
    want=(omega.reshape(B,D)==0).sum(axis=0)
    poly=lambda c:nmod_poly(c,q)
    fractions=[]
    big=np.zeros(D,np.int64)
    for j in range(t+1):
        for factors in combinations(P,j):
            d=math.prod(factors)
            if d>M:continue
            sign=(-1)**j
            rr=[(-k*D)%d for k in range(start,end)]
            if d>=D:
                for r in rr:
                    if r<D:big[r]+=sign
            else:
                v=poly([])
                for r in rr:v[r]=int(v[r])+sign
                den=poly([1]);den[d]=-1
                fractions.append((v,den))
    nf=len(fractions)
    while len(fractions)>1:
        new=[]
        for k in range(0,len(fractions),2):
            a,b=fractions[k]
            if k+1<len(fractions):
                c,d=fractions[k+1]
                a,b=a.mul_low(d,D)+c.mul_low(b,D),b.mul_low(d,D)
            new.append((a,b))
        fractions=new
    a,b=fractions[0]
    pr=a.mul_low(b.inverse_series_trunc(D),D)
    big[:len(pr)]+=np.array(pr.coeffs(),dtype=np.int64)
    val=big%q
    assert np.array_equal(val[~exception],want[~exception])
    return val,exception,nf

def small_corrections(N,K,small):
    C=np.zeros(N,np.uint8)
    for p in small:
        p=int(p)
        if p==2:continue
        for a in range(1,math.isqrt((N-1)//p)+1,2):
            t=a;v=0
            while t%p==0:v+=1;t//=p
            if v%2==0:C[a*a*p]=1
    return C

def recover(special,U,Y,K):
    """The marked positions alone can use individual primality tests."""
    r=np.flatnonzero(special)
    for i in r:
        n=int(i)
        if n%2==0:continue
        for a in range(1,K+1,2):
            if n<=Y*a*a:break
            if n%(a*a)==0 and fmpz(n//(a*a)).is_prime():U[i]=1;break

def mobius21(a):
    for p in range(2,math.isqrt(a)+1):
        if a%p==0:
            if a%(p*p)==0:return 0
            return -mobius21(a//p)
    return 1 if a==1 else -1

def final_blocks(U,small,B,K,h,q):
    """Map by a^2 to a count and 2h moments for every length-B interval. Signed over Z/q.
    Tables are represented by their uncompressed action, with the same address arithmetic.
    """
    N=len(U);D=N//B;G=B*B
    ff=Field(B,2*h)
    c=np.zeros(D,np.int32)
    s=np.zeros((D,ff.J),np.uint8)
    def updates(dst,sign):
        np.add.at(c,dst//B,sign)
        np.bitwise_xor.at(s,dst//B,ff.pw[dst%B])
    updates(small,1)
    for a in range(1,K+1,2):
        mu=mobius21(a)
        if not mu:continue
        a2=a*a
        n=(N-1)//a2+1
        src=np.flatnonzero(U[:n])
        start=a2*(src//G)*G
        dst=start+a2*(src%G)
        assert np.all((start<=dst)&(dst<start+a2*G)&(dst<N))
        updates(dst,mu)
    c%=q
    assert c.max()<=B
    ok,decode=ff.decode(s)
    regular=c<=h
    assert ok[regular].all() and (decode[:,regular].sum(axis=0)==c[regular]).all()
    out=decode.T.copy()
    for i in np.flatnonzero(~regular):
        for j in range(B):out[i,j]=int(fmpz(int(i)*B+j).is_prime())
    assert np.array_equal(out.sum(axis=1),c)
    return out.ravel(),int((~regular).sum())

def erroneous(ff,s,direct,B,jj,allowed):
    ok,rec=ff.decode(s,jj)
    missed=allowed&ok&(rec[:B]!=direct[:B]).any(axis=0)
    first=None
    if missed.any():
        r=int(np.flatnonzero(missed)[0])
        first={"row":r,"observed":s[r,:jj].tolist(),
               "support":np.flatnonzero(direct[:,r]).tolist(),"decoded":np.flatnonzero(rec[:,r]).tolist()}
    return [int((allowed&ok).sum()),int(missed.sum()),first]

def run_case(D,B,K,h,ells,cap,R,t):
    F=B//K; N=B*D; W=B+F; Y=N//(K*K)
    assert D%B==0 and B%K==0 and N*K*K<2**31 and K>=2 and Y>max(R,math.isqrt(N)) and cap>=K
    q=next(i for i in range(2*B+1,4*B) if fmpz(i).is_prime())
    P=[int(p) for p in np.flatnonzero(primearray(R+1)) if p>cap]
    small=np.flatnonzero(primearray(Y+1))
    ff=Field(W,4*h)
    info={"D":D,"B":B,"K":K,"h":h,"ells":ells,"cap":cap,"R":R,"t":t,"x":N-1,"Y":Y,"q":q}
    coeff=np.zeros((W,D),np.uint8)
    signal=np.zeros((D,ff.J),np.uint8)
    broken=np.zeros_like(signal)
    low,loerr,nf=progression(D,0,B,P,t,q)
    high=np.zeros(D,int);hierr=np.zeros(D,bool)
    choose=np.zeros(D,int)
    termsum=numpair=0
    for ell in ells:
        assert D%ell==0 and ell%4==3 and ell>3 and cap>=math.isqrt(ell//3)
        mask=(choose==0)&active_values(D,ell)
        choose[mask]=ell
        s,bad,ref,term,pairs=fold(ell,D,B,K,ff)
        numpair+=pairs;termsum+=term
        coeff[:,mask]=ref[:,mask]
        signal[mask]=s[mask]
        broken[mask]=bad[mask]
        inert=[p for p in P if pow(p,(ell-1)//2,ell)==ell-1]
        c,ex,k=progression(D,B,W,inert,t,q);nf+=k
        for p in inert:
            for j in range(B,W):
                ex[(-j*D)%(p*p)::p*p]=True
        high[mask]=c[mask];hierr[mask]=ex[mask]
    odd=(np.arange(D)&1)!=0
    sq=np.zeros(D,bool);sq[np.arange(1,math.isqrt(N-1)+1)**2%D]=True
    admiss=odd&(choose>0)&~sq
    cand=admiss&~hierr&~loerr
    certified=cand&(low<=h)&(high<=h)
    C=small_corrections(N,K,small).reshape(B,D)
    cor=ff.project(C)
    signal^=cor;broken^=cor;coeff[:B]^=C
    assert np.array_equal(signal,ff.project(coeff))
    lw=coeff[:B].sum(axis=0);hw=coeff[B:].sum(axis=0)
    assert np.all(lw[cand]<=low[cand]) and np.all(hw[cand]<=high[cand])
    ok,rec=ff.decode(signal)
    assert ok[certified].all() and np.array_equal(rec[:,certified],coeff[:,certified])
    info.update(terms=termsum,fold_pairs=numpair,fractions=nf,admiss=int(admiss.sum()),
                certified=int(certified.sum()),nonempty=int((certified&(lw!=0)).sum()),
                nonempty_high=int((certified&(hw!=0)).sum()),
                low_true=int(lw[certified].sum()),high_true=int(hw[certified].sum()),
                carry_error=int((certified&(broken!=signal).any(axis=1)).sum()),
                absent_correction=int((certified&(cor!=0).any(axis=1)).sum()),
                missing_high=int((certified&(ff.project(coeff[:B])!=signal).any(axis=1)).sum()))
    info["no_cert_4"]=erroneous(ff,signal,coeff,B,4,admiss)
    info["no_cert_8"]=erroneous(ff,signal,coeff,B,8,admiss)
    info["no_cert_full"]=erroneous(ff,signal,coeff,B,4*h,admiss)
    U=rec[:B].copy()
    U[:,~certified]=0
    # In small sizes a marked position alone goes to the direct test. Marking the
    # whole tile would force nearly every tile through fallback.
    special=odd&~certified
    recover(np.tile(special,B),U.ravel(),Y,K)
    assert np.array_equal(U[:,admiss],coeff[:B,admiss])
    info["direct"]=int(special.sum())
    info["marked_tiles"]=int(special.reshape(-1,B).any(axis=1).sum())
    info["horiz_heavy"]=int((U.reshape(-1,B).sum(axis=1)>h).sum())
    out,nh=final_blocks(U.ravel(),small,B,K,h,q)
    info["prime_heavy"]=nh
    # Compute reference only after the output sequence has been obtained.
    truth=primearray(N)
    want=np.zeros(N,np.uint8)
    for a in range(1,K+1,2):
        n=(N-1)//(a*a)+1
        if n>Y:want[a*a*(Y+1)::a*a]^=truth[Y+1:n]
    assert np.array_equal(U.ravel(),want)
    info["pi"]=int(out.sum());info["last"]=int(np.flatnonzero(out)[-1])
    info["square_alone_errors"]=int((want[Y+1:]!=truth[Y+1:]).sum())
    info["errors"]=int((out!=truth).sum())
    assert info["errors"]==0
    return info,out
