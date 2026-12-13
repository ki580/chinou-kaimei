"""Upper bound for the mean using exponent sums. Integers only."""
from pathlib import Path
from fractions import Fraction as F
from array import array
from occupancy import up, sievetable, BASE
import argparse

DEN = 100000
def read(path='checks/tilt24.txt'):
    d={}
    for line in Path(path).read_text().splitlines():
        k,g,*vals=map(int,line.split())
        j0=k*(3-2*g)
        assert g in (0,1) and k>=1 and (k,g) not in d
        assert len(vals)==13+g-j0 and all(0<=v<=DEN for v in vals)
        d[k,g]=[0]*j0+vals
    return d
WBASE=10**17
def advance(old,k,a,m):
    lo,hi=old
    z=k*a*m
    lower=array('q',[0])*(z+1)
    upper=array('q',[0])*(z+1)
    l=h=0
    if k==1:
        for j in range(z,24*m):
            l+=WBASE//(j+1)
            h+=up(WBASE,j)
            lower.append(l);upper.append(h)
    else:
        for j in range(z,24*m):
            l+=lo[j-a*m]//(j+1)
            h+=up(hi[j+1-a*m],j)
            lower.append(l);upper.append(h)
    return lower,upper

def check(m,tbl,cutoff=13):
    # s=(.625-u)*24. w_1(u)=1/u. A_k is integral of w_k.
    sf,sl=sievetable(m,15*m)
    partial=sf[15*m]*8*DEN*WBASE*m
    denom=5*BASE*WBASE*DEN*m
    print('empty',float(F(partial,denom)),flush=True)
    old={}
    K=max(k for k,g in tbl)
    tail=0
    for k in range(1,24):
        if k<=K:
            t=0
            for g in [0,1]:
                if (k,g) not in tbl:continue
                vals=tbl[k,g]
                end=(13 if g else 12)*m
                start=k*(1 if g else 3)*m
                if g and k==1:end=3*m
                for j in range(start,end):
                    j0,b=divmod(j,m)
                    v0,v1=vals[j0:j0+2]
                    num=v0*m+b*(v1-v0)
                    s=15*m-j
                    if k%2==0:
                        v=max(num,num+v1-v0)
                        f=up(24*sf[s]*m,s-1)
                        if g:
                            u=WBASE if k==1 else old[1][1][j+1-m]
                            if k>=2 and j>=3*k*m:u-=old[3][0][j-3*m]
                        else:
                            u=WBASE if k==1 else old[3][1][j+1-3*m]
                        w=up(max(u,0),j)
                        t+=v*f*w
                    else:
                        v=min(num,num+v1-v0)
                        f=(24*sl[s-1]*m)//s
                        if g:
                            u=WBASE if k==1 else old[1][0][j-m]
                            if k>=2 and j>=3*k*m:u-=old[3][1][j+1-3*m]
                        else:
                            u=WBASE if k==1 else old[3][0][j-3*m]
                        w=max(u,0)//(j+1)
                        t-=v*f*w
            partial+=5*t
            print(k,'term',float(F(5*t,denom)),'sum upper',float(F(partial,denom)),flush=True)
        if k<=3:old[3]=advance(old.get(3,(None,None)),k,3,m)
        if k>=14:
            from math import factorial
            if k+1>=cutoff:
                tail+=up(WBASE*(1<<k)*(23-k)**k*24,(24-k)*factorial(k)*factorial(k+1))
            continue
        old[1]=advance(old.get(1,(None,None)),k,1,m)
        if k+1>=cutoff:
            # w_{k+1}(1)=A_k(1-a)
            tail+=(1<<k)*old[1][1][23*m]
    return F(partial,denom),F(tail,WBASE)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--mesh',type=int,default=50000)
    ap.add_argument('--path',default='checks/tilt24.txt')
    ap.add_argument('--cutoff',type=int,default=13)
    args=ap.parse_args()
    du,tail=check(args.mesh,read(args.path),args.cutoff)
    print('D x1e9 upper',up(du.numerator*10**9,du.denominator))
    print('N tail x1e9 upper',up(tail.numerator*10**9,tail.denominator))
