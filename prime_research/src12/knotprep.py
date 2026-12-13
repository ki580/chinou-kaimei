"""Integer tables for conditional Jensen/Cauchy upper bounds on N."""
from fractions import Fraction as F
from math import factorial,prod,comb
from functools import lru_cache
from occupancy import convolve,up
from knotmean import read,DEN
from pathlib import Path
import argparse

@lru_cache(None)
def irwin(k,j):
    # (k-1)! times density of sum of k uniforms at j+x, 0<x<1
    if not (0<=j<k):return [0]
    return [comb(k-1,r)*sum((-1)**i*comb(k,i)*(j-i)**(k-1-r)
                             for i in range(j+1)) for r in range(k)]
@lru_cache(None)
def vol(k,l):
    return F(irwin(k,l)[0],factorial(k-1))
@lru_cache(None)
def split(k,l,m):
    # conditional density of Y=sum of first m coordinates at j+x
    assert 1<=m<k
    z=[]
    den=vol(k,l)*factorial(m-1)*factorial(k-m-1)
    for j in range(max(0,l+m-k),min(l,m)):
        p=irwin(m,j)
        # density of complement at l-j-x, reflected
        q=irwin(k-m,(k-m)-(l-j))
        c=[x/den for x in convolve(p,q)]
        z.append((j,c))
    assert sum(trint(c,1) for j,c in z)==1
    return z
def trint(p,x):
    if not x:return F(0)
    if x==1:return sum(F(t,r+1) for r,t in enumerate(p))
    return sum(t*x**(r+1)/(r+1) for r,t in enumerate(p))
def variance(k,l):
    c=split(k,l,1)[0][1]
    assert trint([0]+c,1)==F(l,k)
    return (trint([0,0]+c,1)-F(l*l,k*k))/(k-1)
def pos(c,a,b):
    # positive part of a + b*x, 0<x<1
    if a<=0 and a+b<=0:return F(0)
    g=convolve(c,[a,b])
    if min(a,a+b)>=0:return trint(g,1)
    t=F(-a,b)
    return trint(g,t) if b<0 else trint(g,1)-trint(g,t)
def entry(k,l,m,g,j,r,vals):
    # z=(sum j_i+Y)/r ; scale=k*r*DEN
    def line(z):
        i=z//(k*r)
        if i+1>=len(vals):return 0,0
        d=vals[i+1]-vals[i]
        sign=(-1)**m
        return (k*r*vals[i]+d*(z-k*r*i))*sign,k*d*sign
    B,u=line(k*j+m*l)
    loss=F(0)
    for h,c in split(k,l,m):
        b,v=line(k*(j+h))
        loss+=pos(c,B+(u//k)*(k*h-m*l)-b,u-v)
    return B,u,up(loss.numerator,loss.denominator)

def create(out,rs,tbl,start=2):
    print(len(rs),file=out)
    for k,r in enumerate(rs,start):
        print(k,r,file=out)
        for l in range(1,k):
            v=variance(k,l)
            print(up(10**8*v.numerator,v.denominator),file=out)
            for m in range(1,k):
                for g in range(2):
                    vals=tbl.get((m,g))
                    lo=(3-2*g)*r*m
                    hi=min((12+g)*r,(24-k+m)*r-l+1)
                    if vals is None or hi<=lo:
                        print(0,0,file=out)
                        continue
                    print(lo,hi,file=out)
                    for j in range(lo,hi):
                        print(*entry(k,l,m,g,j,r,vals),file=out)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--rs',type=int,nargs='+',default=[48,20,36,13,8,6,5,4,3,2,2])
    ap.add_argument('--start',type=int,default=2)
    ap.add_argument('--path',default='checks/tilt24.txt')
    ap.add_argument('--out',default='checks/knots.dat')
    args=ap.parse_args()
    with open(args.out,'w') as f:create(f,args.rs,read(args.path),args.start)
