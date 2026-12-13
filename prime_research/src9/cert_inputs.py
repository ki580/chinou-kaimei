"""Rigorous Gaussian weights for Chapter 130. Requires python-flint 0.9.
All integers sent to the checker are verified upper bounds.
"""
import argparse
from collections import Counter
from math import comb, isqrt
from pathlib import Path
from flint import arb,ctx

ctx.prec=144
S=1<<31
pi=arb.pi()
sqrt2=arb(2).sqrt()
sqrt3=arb(3).sqrt()
sqrt2pi=(2*pi).sqrt()

def cdf(x):
    return (-x/sqrt2).erfc()/2

def pdf(x):
    return (-x*x/2).exp()/sqrt2pi

def upper(x):
    v=int((x*S).upper().ceil().unique_fmpz())
    if not (x*S < v+1 and v>=0):
        raise AssertionError('invalid integral')
    return v

def poly():
    # Integral over 0..sqrt(3) of (1+t^2)^(n-1) / n!
    c=[pi/3]
    f=1
    for n in range(1,50):
        f*=n
        c.append(sqrt3*sum(arb(comb(n-1,i)*3**i)/(2*i+1)
                           for i in range(n))/f)
    return c

COEF=poly()
def loss_pair_upper(x):
    t=-x*x/2
    v=COEF[-1]
    for a in COEF[-2::-1]:
        v=v*t+a
    return min(S,upper(cdf(-x)-v/pi))

def put(f,data):
    f.write(' '.join(map(str,data))+'\n')

def main(q,m,k,out):
    assert 24<=q<=512 and q%4==0 and m<=200 and k<=30
    C=7*q//2
    Y=7*q//4
    ticks=[3*i*(5*i+m) for i in range(m+1)]
    den=24*m*m
    assert ticks[-1]*4==3*den
    out=Path(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',encoding='ascii',newline='\n') as f:
        put(f,[S,q,C,Y,m,k])
        put(f,[loss_pair_upper(arb(j)/q) for j in range(-Y,Y+1)])
        put(f,[upper(cdf(arb(2*j)/q)) for j in range(-C-Y,C+Y+1)])
        for i in range(1,m+1):
            top=ticks[i]-ticks[i-1]
            rem=den-ticks[i]
            # widths in integer grid units
            var=arb(top*q*q)/den
            sig=var.sqrt()
            E=1/(1-1/(8*var))
            R=1+isqrt((81*top*q*q)//den)
            # R nodes on either side suffice for >9 std. deviations
            assert R*R*den > 81*top*q*q and E < 1.1
            put(f,[R,rem,den])
            prevP=cdf(-arb(R)/sig)
            prevp=pdf(-arb(R)/sig)
            a=[];b=[]
            for r in range(-R,R):
                u=arb(r+1)/sig
                P,p=cdf(u),pdf(u)
                mass=P-prevP
                right=sig*(prevp-p)-r*mass
                left=mass-right
                a.append(upper(left*E));b.append(upper(right*E))
                prevP,prevp=P,p
            assert sum(a)+sum(b)<S*11//10
            put(f,a)
            put(f,b)
    print(out,out.stat().st_size)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--q',type=int,default=160)
    ap.add_argument('--m',type=int,default=40)
    ap.add_argument('--k',type=int,default=14)
    ap.add_argument('--output',default='data/v9/cert.txt')
    args=ap.parse_args()
    main(args.q,args.m,args.k,args.output)
