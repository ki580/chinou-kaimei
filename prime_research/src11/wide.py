"""Lower sums with an optional restriction on the available exponents."""
from multiplier import log_ratio, S
from pathlib import Path
import json

def ratio(l,bnum=0,bden=1):
    # D = (1+l+l²/2)(1+bnum/bden)+l³/6
    a=3*(2*S*S+2*l*S+l*l)*S
    d=a*(bden+bnum)+l**3*bden
    return S*(d-6*S**3*bden)//d

def certificate(h=250000,n=4030,r=None,add=None):
    # index i = exponent i/h; use only full intervals
    total=0
    for i in range(1,n+1):
        b=h-14*i
        if r is not None:
            b=min(b,5*h-10*r*i)
        a=20*i
        ln=log_ratio(b,a)
        total+=ratio(ln,*(add(i,h,a,b) if add else ()))
    j=S//2+total//h
    return dict(r=r,h=h,N=n,scale=S,min_j=j,formatted="0."+str(j).zfill(20))
if __name__=='__main__':
    data=certificate(h=2500000,n=40300)
    assert data['min_j']>512765*S//1000000
    print(data)
    (Path(__file__).resolve().parents[1]/'checks'/'wide.json').write_text(json.dumps(data,indent=1)+'\n')
