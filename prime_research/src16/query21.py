"""Enumerative rank/select, no exponential tables in this small-scale check."""
from math import comb
import bisect
import numpy as np

def lexnum(z,cols):
    lo=0;k=len(cols);r=0
    for j in cols:
        j=int(j)
        assert lo<=j<=z-k
        r+=comb(z-lo,k)-comb(z-j,k)
        lo=j+1;k-=1
    return r

def unlex(z,k,r):
    lo=0
    assert r<comb(z,k)
    cols=[]
    while k:
        a=lo;b=z-k+1;t=comb(z-lo,k)
        while b>a+1:
            m=(a+b)//2
            if t-comb(z-m,k)>r:b=m
            else:a=m
        r-=t-comb(z-a,k)
        cols.append(a);lo=a+1;k-=1
    assert r==0
    return cols

def encode(a,z,bound):
    N=len(a);S=[];starts=[];lengths=[];weights=[]
    total=pos=heavy=0
    for i in range(0,N,z):
        cols=np.flatnonzero(a[i:i+z]); k=len(cols)
        weights.append(k);starts.append(total);total+=k
        if k<=bound:
            r=lexnum(z,cols)
            bits=(comb(z,k)-1).bit_length()
            assert r.bit_length()<=bits
            S.append(r);pos+=bits
        else:S.append(cols.tolist());heavy+=1
    return S,np.array(weights),np.array(starts),pos,heavy

def decode(z,S,weights):
    return [v if isinstance(v,list) else unlex(z,int(k),v) for k,v in zip(weights,S)]

def query_test(a,z,bound,gap=8,piece=16):
    """Build from the predicted bits. Verify the index only after both streams are encoded."""
    N=len(a);m=int(a.sum())
    S,w,starts,cost,heavy=encode(a,z,bound)
    bit=np.zeros(m,np.uint8); nonempty=np.flatnonzero(w)
    bit[starts[nonempty]]=1
    T,wt,st,tcost,ht=encode(bit,piece,piece)
    bases=[];diff=[];wide=0
    for i in range(0,len(nonempty),gap):
        group=nonempty[i:i+gap]
        if group[-1]-group[0]>gap**3:base=0;wide+=1
        else:base=group[0]
        bases.append(base);diff.extend(group-base)
    # read
    local=decode(z,S,w)
    count=np.empty(N,np.int64)
    for i,u in enumerate(local):
        j=min(z,N-i*z)
        count[i*z:i*z+j]=starts[i]+np.searchsorted(np.array(u,int),np.arange(j),side="right")
    assert np.array_equal(count,np.cumsum(a))
    rr=np.empty(m,np.int64)
    for i,u in enumerate(decode(piece,T,wt)):
        j=min(piece,m-i*piece)
        rr[i*piece:i*piece+j]=st[i]+np.searchsorted(np.array(u,int),np.arange(j),side="right")-1
    idx=np.array(bases)[rr//gap]+np.array(diff)[rr]
    loc=np.arange(m)-starts[idx]
    positions=np.fromiter((int(i)*z+local[i][k] for i,k in zip(idx,loc)),dtype=np.int64)
    assert np.array_equal(positions,np.flatnonzero(a))
    nxt=np.r_[positions,N][count]
    actual=np.minimum.accumulate(np.where(a,np.arange(N),N)[::-1])[::-1]
    assert np.array_equal(nxt,np.r_[actual[1:],N])
    return dict(z=z,bound=bound,weight=m,rank=N,select=m,next=N,heavymacro=heavy,
                blocks=len(w),wide=wide,payload_without_heavy=cost,select_payload=tcost)

if __name__=="__main__":
    for z in range(1,13):
        for r in range(1<<z):
            u=[i for i in range(z) if (r>>i)&1]
            assert u==unlex(z,len(u),lexnum(z,u))
    a=np.zeros(10003,np.uint8);a[[0,10,11,12,47,48,109,9678,9889,9999]]=1
    print(query_test(a,8,2,gap=4))
