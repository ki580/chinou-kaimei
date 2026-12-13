"""Rigorous rational lower sums for (1268). No floating-point in certificates."""
from pathlib import Path
import json
S=10**20

def log_ratio(n,d,it=50):
    # natural log n/d >= q/S for n>=d>=1
    assert n>=d>0
    j=0
    while n>=2*d:
        d*=2
        j+=1
    def odd(t):
        term=t
        out=0
        for i in range(it):
            out+=2*term//(2*i+1)
            term=(term*t//S)*t//S
        return out
    return j*odd(S//3)+odd((n-d)*S//(n+d))

def ratio(l):
    d=6*S**3+6*S**2*l+3*S*l*l+l**3
    return S*(d-6*S**3)//d

def certificate(r,n=50000):
    # delta_i = i / (2n(r+2))
    h=2*n*(r+2)
    total=0
    for i in range(1,n+1):
        ln=log_ratio(min(h-14*i,5*h-10*r*i),20*i)
        total+=ratio(ln)
    j=S//2+total//h
    return dict(r=r,N=n,scale=S,min_j=j,formatted="0."+str(j).zfill(20))

if __name__=="__main__":
    data=[certificate(r) for r in [19,17]]
    assert data[0]['min_j']>516015*S//1000000
    assert data[1]['min_j']>516666*S//1000000
    print(data)
    (Path(__file__).resolve().parents[1]/'checks'/'multiplier.json').write_text(json.dumps(data,indent=1)+'\n')
