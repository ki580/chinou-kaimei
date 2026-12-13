"""Exact-rational checks of margins in the six-prime construction, chapters 214-218."""
from fractions import Fraction as Q
import json
from pathlib import Path


def log_bounds(x, n=40):
    y=(x-1)/(x+1)
    s=2*sum(y**(2*k+1)/(2*k+1) for k in range(n))
    return s, s+2*y**(2*n+1)/(2*n+1)/(1-y*y)


def check():
    a=[Q(x,10000) for x in (72,136,208,305,429,553)]
    b=[Q(x,10000) for x in (136,208,305,429,552,980)]
    tick=Q("0.000001")
    delta=Q("0.0032")
    sigma=Q("0.00000002")
    limit=Q("0.5")+delta
    split=Q(".435")
    assert all(x<y for x,y in zip(a,b))
    assert all(x<=y for x,y in zip(b,a[1:]))
    assert sum(b)<Q(".48")
    assert min(a)>delta+5*tick
    gap=Q(".0136")
    base=20*tick
    total=0
    for i,(x,y) in enumerate(zip(a,b)):
        if i!=3:
            assert y<=gap+total
            total+=x
    assert limit-Q(1,3)+base-a[3]<total
    assert Q(".499995")-split+base>b[3]
    assert limit-split+base<total
    assert base>5*tick
    g=Q(".01363")
    assert gap+base<g
    h=Q(".02004")
    assert 2*delta+g+tick<h
    assert Q(".000019")-5*tick>Q(".000013")
    q=limit-split+g
    assert split-4*q>Q(".107")
    assert (split-g)/2>Q(".1")
    assert 2*(h+2*tick)-Q(".05")<Q("-.009")
    assert Q(".499995")-split>h+tick+Q(".044")
    assert a[3]>h
    assert Q(2,3)-limit-g-b[3]>Q(".1068")
    assert Q(1,3)-limit/2>Q(".08173")
    assert (Q(".499995")-h)/2>Q(".0816")
    assert (a[3]-h)/2>Q(".00035")
    assert Q(".0204")-h>Q(".00035")
    assert 47+53*Q(".509")<74
    assert 1-Q(1,1)/(1+Q("0.0000000005"))<Q("0.0000000005")
    def coeff(M):
        lo=hi=delta
        for x,y in zip(a,b):
            u,v=log_bounds(y/x,M)
            lo*=u/(1+u)
            hi*=v/(1+v)
        return (Q("0.5")-5*sigma+lo, Q("0.5")-5*sigma+hi)
    assert coeff(10)[0]>Q(".5000018")
    u,v=coeff(40)
    den=10**25
    def dec(x,ceil=False):
        m=x*den
        k=-((-m)//1) if ceil else m//1
        return "0."+str(k).zfill(25)
    return dict(lower=dec(u),upper=dec(v,True),max_width_exponent=1e-9,
                intervals=[[float(x),float(y)] for x,y in zip(a,b)],
                max_total=float(sum(b)),claims="finite arithmetic margins only")


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
