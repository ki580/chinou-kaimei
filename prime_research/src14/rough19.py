"""Finite test of the sparse observation, series, decoding and fallback.
Parameter C0*v is replaced by an explicit squarefree cutoff, with all
first omitted products marked. Results should be exact for arbitrary H.
"""
from flint import nmod_poly as F
from math import gcd, prod, isqrt
import itertools
from functools import lru_cache
from time import perf_counter

def primes(n):
    a=bytearray([1])*(n+1);a[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p::p]=bytes((n-p*p)//p+1)
    return [i for i,z in enumerate(a) if z]
def gf_mul(x,y,k=5):
    assert k==5
    r=0
    while y:
        if y&1:r^=x
        x<<=1
        if x>>k:x^=0x25
        y>>=1
    return r
def columns(B,h,k):
    for j in range(B):
        t=1;v=0
        for i in range(2*h):
            v|=t<<(k*i)
            t=gf_mul(t,j,k)
        yield v
def divisors(R,H):
    P=primes(R);I=[];O=[]
    def rec(d,i,mu):
        if d>H:
            O.append(d);return
        I.append((d,mu))
        for a in range(i,len(P)):rec(d*P[a],a+1,-mu)
    rec(1,0,1)
    return I,O
def evaluate_moduli(values,u):
    if not values:return []
    rows=[values]
    while len(rows[-1])>1:
        a=rows[-1]
        rows.append([a[i]*a[i+1] if i+1<len(a) else a[i] for i in range(0,len(a),2)])
    cur=[u%rows[-1][0]]
    for a in reversed(rows[:-1]):
        cur=[cur[i//2]%x for i,x in enumerate(a)]
    return cur
def rough(start,N,R,H,B=16,h=4):
    assert N%B==0 and B==16
    k=B.bit_length();m=N//B;q=1<<k
    p=primes(R)
    cols=list(columns(B,h,k))
    D={}
    for r in range(h+1):
        for t in itertools.combinations(range(B),r):
            v=0
            for j in t:v^=cols[j]
            assert v not in D
            D[v]=t
    I,O=divisors(R,H)
    marked=bytearray(m)
    for d in O:
        for j in range((-start)%d,N,d):
            marked[j//B]=1
    n_initial=sum(marked)
    # Fixed denominators for all O(v^2) binary channels.
    den={a:F([1],a) for a in (2,q)}
    numer=[F([0],q)]+[F([0],2) for _ in range(2*h*k)]
    for d,sign in I:
        for a in (2,q):
            den[a]=(den[a]*(1-F([0,1],a).left_shift(d-1)))
    for d,sign in I:
        counts=[0]*d
        vectors=[0]*d
        for pos in range((-start)%d,d*B,d):
            i,j=divmod(pos,B)
            counts[i]+=sign
            vectors[i]^=cols[j]
        for a in (q,2):
            factor,rem=divmod(den[a],1-F([0,1],a).left_shift(d-1))
            assert not rem
            if a==q:
                numer[0]+=factor*F(counts,q)
            else:
                for bit in range(2*h*k):
                    numer[bit+1]+=factor*F([(x>>bit)&1 for x in vectors],2)
    inv={a:den[a].inverse_series_trunc(m) for a in (2,q)}
    def series(num,mod):
        c=[int(z) for z in num.mul_low(inv[mod],m).coeffs()]
        return c+[0]*(m-len(c))
    counts=series(numer[0],q);vectors=[0]*m
    for bit,num in enumerate(numer[1:]):
        if not num:continue
        for j,b in enumerate(series(num,2)):vectors[j]|=b<<bit
    direct=[];ok=[];decoded=0
    for j,c in enumerate(counts):
        x=start+j*B
        if marked[j] or c>h:direct.extend(range(x,x+B))
        else:
            t=D[vectors[j]]
            assert len(t)==c
            ok.extend(x+s for s in t)
            decoded+=c
    # R# is tiny in these tests. This still runs through the remainder tree.
    for n,r in zip(direct,evaluate_moduli(direct,prod(p))):
        if gcd(n,r)==1:ok.append(n)
    ok.sort()
    return ok,dict(blocks=m,initial=n_initial,overfull=len(direct)//B-n_initial,
                   decoded=decoded,total=len(ok),den_degree=den[2].degree(),modulus=q,
                   included=len(I),frontier=len(O))
def extract_primes(start,N,R,ok):
    stop=start+N-1
    assert start>isqrt(stop)
    mark=bytearray(N)
    for p in primes(isqrt(stop)):
        if p>R:
            j=(-start)%p
            if j<N:mark[j::p]=bytes([1])*((N-j-1)//p+1)
    return [x for x in ok if not mark[x-start]]
