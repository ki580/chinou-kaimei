"""Rational certificate with a weighted Charlier basis. See chapters 244-246."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from multiplier import S, log_ratio
from composite import verify, F, D
import sys,json

@lru_cache(None)
def ln(a,b):
    return log_ratio(a,b)

def certificate(wits,n=12000,d=160,b0=130,slope=17):
    # exponents measured in units 1/h
    h=2*(slope+2)*n*1000*4*d
    step=h//(4*d)
    unit=h//(2*(slope+2)*n)
    total=0
    for i in range(1,n+1):
        z=i*unit
        a=2*z
        b=min(h*b0//1000,h//2-slope*z)
        u=min(b,h//10-7*z//5)
        if a>=b:continue
        # lambda_i for main marks
        L=[]
        for j in range(1,d+1):
            y=max(a,(j-1)*step)
            x=min(b,j*step)
            if x>y:L.append((j,j*ln(x,y)))
        # eta_k for extra marks
        etas=[0]*(d+1)
        for row in wits:
            m=row['m'];c=row['c']
            if a*row['u']>=m*u:continue
            last=d-(a*c//(step*m)+1)
            if last>=0:etas[last]=max(etas[last],row['eta_S'])
        for k in range(d,0,-1):etas[k-1]=max(etas[k],etas[k-1])
        # coefficient of exp(sum lambda_j t^j)
        U=[S]+[0]*d
        for k in range(1,d+1):
            v=0
            for j,l in L:
                if j>k:break
                v+=l*U[k-j]
            U[k]=v//(k*S)
        Z=sum(v*(S+e) for v,e in zip(U,etas))
        total+=S*(Z-S*S)//Z
    val=S//2+total*unit//h
    return dict(b0=b0,slope=slope,N=n,d=d,scale=S,min_j=val,
                formatted="0."+str(val).zfill(20))
if __name__=="__main__":
    wits=[verify(p) for p in sorted(F.glob('16_*.txt'))]
    if sys.argv[1:]:
        print(certificate(wits,*map(int,sys.argv[1:])))
    else:
        out=[certificate(wits),certificate([])]
        print(out)
        (D/"balanced.json").write_text(json.dumps(out,indent=1)+'\n')
