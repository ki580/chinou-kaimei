"""Integer certificate for the signed sieve. Python standard library only.
Run from prime_research with python src12/occupancy.py.
"""
from pathlib import Path
from collections import Counter
from math import prod, comb, factorial
from itertools import product
from functools import lru_cache
from array import array
from fractions import Fraction as F
import argparse

SCALE = 10**8
BASE = 10**13
OUT = 10**17
def up(a,b):
    return -((-a)//b)
def parts(total, smallest):
    if total==0:
        yield ()
    for i in range(smallest,total+1):
        for rest in parts(total-i,i):
            yield (i,)+rest
def aut(p):
    return prod(factorial(v) for v in Counter(p).values())
def choices(p):
    b=Counter(p)
    for counts in product(*(range(i+1) for i in b.values())):
        a=tuple(x for x,t in zip(b,counts) for _ in range(t))
        yield a,prod(comb(k,t) for k,t in zip(b.values(),counts))
def convolve(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j]+=x*y
    return z
def truncated(j,h):
    # p(x) >= 1/(j+x) on [0,1], value times j*(j+1)^h.
    # f(x)=1{x>=0}*p(x)-1{x>=1}*p(x).
    # Coefficients of x^k/k! for p(x) and of (x-1)^k/k! for -p(x).
    a=[j*(j+1)**(h-i-1) for i in range(h)]+[1]
    b=[factorial(i)*(-1)**i for i in range(h+1)]
    return ([b[k]*sum(a[i]*comb(i,k) for i in range(k,h+1)) for k in range(h+1)],
            [-f*g for f,g in zip(a,b)])
@lru_cache(maxsize=3000)
def splice(a,h):
    if not a:
        return ((1,),)
    v=splice(a[:-1],h)
    c0,c1=truncated(a[-1],h)
    out=[[0]*(1+h*len(a)) for _ in range(len(a)+1)]
    for i,p in enumerate(v):
        for r,q in enumerate((c0,c1)):
            for j,x in enumerate(convolve(p,q)):
                out[i+r][j]+=x
    return tuple(tuple(row) for row in out)
@lru_cache(None)
def fac(k):
    return factorial(k)
def pd_upper(a,l,n,h):
    k=len(a)
    assert 0<l<k
    deg=(h+1)*k-1
    z=0
    for j,p in enumerate(splice(a,h)[:l]):
        z+=sum(x*(l-j)**(k-1+i)*(fac(deg)//fac(k-1+i)) for i,x in enumerate(p))
    assert z>0
    return up(OUT*n*z,fac(deg)*prod(j*(j+1)**h for j in a)*aut(a))
def penalty(n,y,tbl,h):
    b=Counter()
    vals=Counter()
    for l in range(1,n//y):
        for p in parts(n-l,y):
            if len(p)<=l:
                continue
            b[len(p)]+=1
            u=sum(tbl.get(a,0)*w for a,w in choices(p))
            if u<0:
                vals[len(p)]+=(-u)*pd_upper(p,l,n,h)
    print('configurations',sum(b.values()),dict(sorted(b.items())))
    print('negative contributions per k',[(k,up(x*10**8,OUT*SCALE)) for k,x in sorted(vals.items())],'units 1e-8')
    return up(sum(vals.values()),SCALE)
def sievetable(m,hi):
    # At grid j/m, bounds times BASE on s*e^(-gamma)*F, s*e^(-gamma)*f.
    a=[array('q',[x])*(2*m+1) for x in (2*BASE,0,2*BASE,0)]
    for j in range(2*m,hi):
        a[0].append(a[0][-1]+up(a[1][j+1-m],j-m))
        a[1].append(a[1][-1]+up(a[0][j+1-m],j-m))
        a[2].append(a[2][-1]+a[3][j-m]//(j+1-m))
        a[3].append(a[3][-1]+a[2][j-m]//(j+1-m))
    return a[0],a[3]
def baseline(n,y,tbl,h,rep):
    assert h%4==0
    m=2*h*y*rep
    hi=5*n*2*h*rep//8
    a,b=sievetable(m,hi)
    @lru_cache(None)
    def weights(p,pos):
        if not p:
            return [1]
        fn=up if pos else int.__floordiv__
        w=[fn(2*BASE,2*h*p[-1]+2*i+1) for i in range(h)]
        return convolve(weights(p[:-1],pos),w)
    s=0
    for p,c in tbl.items():
        k=len(p)
        assert 2*(sum(p)+k)<n and (5*n-8*(sum(p)+k))>=8*y
        table=a if c>0 else b
        u=0
        for i,x in enumerate(weights(p,c>0)):
            j=hi-(sum(p)*2*h+k+2*i)*rep
            assert m<=j<=hi
            val=table[j]
            u+=x*(up(m*val,j) if c>0 else m*val//j)
        # Tensor midpoint error. On each axis, bound variation of the derivative,
        # including a possible jump at s=2.
        err=sum(F(6,y*y)+F(4,j*y)+F(4,j*j)+F(1,y) for j in p)
        err=F(err)/(8*h*h*prod(p))
        v=F(n, y*aut(p)*SCALE)*(c*F(u,BASE**(k+1))+abs(c)*err)
        s+=up(v.numerator*OUT,v.denominator)
    return s
def read(path):
    tbl={}
    for line in Path(path).read_text().splitlines():
        c,*p=map(int,line.split())
        assert p==sorted(p) and tuple(p) not in tbl
        tbl[tuple(p)]=c
    assert tbl[()]==SCALE
    return tbl
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=55)
    ap.add_argument('--y',type=int,default=4)
    ap.add_argument('--table',default='checks/tilt55.txt')
    ap.add_argument('--mesh',type=int,default=80)
    ap.add_argument('--rep',type=int,default=160)
    ap.add_argument('--deg',type=int,default=4)
    args=ap.parse_args()
    n,y=args.n,args.y
    c=read(args.table)
    assert args.deg>=1 and args.rep>0 and args.mesh>0
    assert all(j>=y and 2*(j+1)<n for a in c for j in a)
    print('terms',len(c),'n',n,'a',F(y,n))
    d=baseline(n,y,c,args.mesh,args.rep)
    print('mean upper',d,'/',OUT)
    z=penalty(n,y,c,args.deg)
    print('negative upper',z,'/',OUT)
    assert 0<d and 0<=z<OUT
    print('occupation lower, rounded down',((OUT-z)*10**9)//d,'/ 1000000000')
    print('certificate gap',(1000*(OUT-z)-327*d),'/',1000*OUT)
    assert 1000*(OUT-z)>327*d
if __name__=='__main__':
    main()
