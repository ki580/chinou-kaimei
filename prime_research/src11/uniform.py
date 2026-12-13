"""(1271)-(1273) certificate using a rectangular mesh and integer arithmetic."""
from pathlib import Path
from multiplier import S,log_ratio
import json

def estimate(n=800,bands=200):
    # tile size 1/(20n); p_i lies in ((i-1)h,ih], q_j in ((j-1)h,jh].
    raw=[0,0]+[log_ratio(i,i-1) for i in range(2,2*n+1)]
    # upward correction after flooring in log_ratio. For i>=2,
    # argument<=2; two calls with z<=1/3, at most 50 iterations
    # (including the zero call), error < 2000 units.
    low=[0]
    for t in raw: low.append(low[-1]+t)
    def part(l,r):
        return low[r+1]-low[l]
    h=1000*bands
    d=20*n
    res=[]
    for k in range(1,bands):
        # delta=k/h; condition j-1+i-1 > (1/10+12*delta)*d;
        # j+3i/5 < (1/10-4*delta)*d
        off=[None]*(2*n+1)
        A=B=C=0
        for i in range(2,n+1):
            if (i-1)*h<=40*k*d or i*h>=(h//20-7*k)*d: continue
            l=max(n+1,(h//10+12*k)*d//h+3-i)
            r=min(2*n,((h//10-4*k)*d-3*i*h//5-1)//h)
            if l>r:continue
            assert (i+l-2)*h>(h//10+12*k)*d
            assert (5*r+3*i)*h<5*(h//10-4*k)*d
            assert i+r<3*n
            x=raw[i];y=part(l,r)
            A+=x*y; B+=x*y*y
            for j in range(l,r+1):
                off[j]=x+(off[j] or 0)
        C=sum(t*t*raw[j] for j,t in enumerate(off) if t)
        # all upper moments by multiplying by (1+epsilon)^4
        # since h_tile>=1/(20*n), n<=2000.
        assert n<=2000
        g=10**11
        D=A*S*S+A*A+(B+C)*S
        gain=0 if not D else S*A*A*g**4//(D*(g+1)**4)
        res.append(gain)
    result=S//2+sum(res)//h
    return dict(n=n,bands=bands,lower_bound=result,scale=S,
                formatted='0.'+str(result).zfill(20),
                gains=res)
if __name__=='__main__':
    data=estimate()
    print(data['formatted'])
    (Path(__file__).resolve().parents[1]/'checks'/'uniform.json').write_text(json.dumps(data,indent=1)+'\n')
