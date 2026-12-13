"""Enumerate all primes in a dyadic block. Exact finite-sample conditional
entropy and maximum hit fraction (with a complete table), plus a chronological
test of a trained-only suffix predictor. The two metrics are very different.
"""
from math import prod, log, isqrt
import numpy as np
from plan import pack,Journal
from core import primes_le,sieve

K=24
BASE=65536

def block(b):
    X=1<<b
    padding=min(16384,X//2)
    left=X-padding
    right=2*X+padding
    p=np.flatnonzero(np.frombuffer(sieve(left,right-left,primes_le(isqrt(right))),np.uint8))+left
    i,j,k=np.searchsorted(p,[X,X+X//2,2*X])
    if i<K or k==len(p) or np.diff(p).max()>=BASE:
        raise ArithmeticError("insufficient padding or base")
    return (p[i-K:k+1].copy(),int(j-i))

def mode_tables(ctx,g):
    # Integer (context, future gap) with unique packing; no hashes.
    pair,count=np.unique(ctx*BASE+g,return_counts=True)
    code=pair//BASE
    ids,first=np.unique(code,return_index=True)
    best=np.maximum.reduceat(count,first)
    total=np.add.reduceat(count,first)
    return pair,count,code,ids,first,best,total

def finite(ctx,g):
    pair,count,code,ids,first,best,total=mode_tables(ctx,g)
    n=len(g)
    h=((total*np.log(total)).sum()-(count*np.log(count)).sum())/n
    return dict(n=n,distinct=len(ids),unique=int(np.count_nonzero(total==1)),
                certain=int(total[total==best].sum()),oracle_hit=int(best.sum()),H=float(h),
                largest=int(total.max()),distinct_joint=len(pair))

def trained(ctx,g,seen):
    pair,count,code,ids,first,best,total=mode_tables(ctx,g)
    ties=np.where(count==np.repeat(best,np.diff(first,append=len(pair))),pair%BASE,BASE)
    mode=np.minimum.reduceat(ties,first)
    loc=np.searchsorted(ids,seen)
    loc[loc==len(ids)]=0
    available=(ids[loc]==seen)
    return available,mode[loc],total[loc]

def table(p,ntrain,M):
    """For each length, the input is x%M plus that many gaps preceding x.
    Mode estimates use only the earlier half. Test falls back to the longest
    shorter seen suffix. Ties to smallest. Exclude K+1 starts at split so
    that even the first test history uses strictly later primes."""
    n=len(p)-K-1
    g=np.diff(p)
    future=g[K:]
    ctx=p[:-1]%M
    test=ntrain+K+1
    prev=np.full(n-test,2,dtype=np.int64)
    robust=prev.copy()
    result=[]
    for k in range(K+1):
        key=ctx[K-k:]
        row=finite(key,future)
        avail,mod,support=trained(key[:ntrain],future[:ntrain],key[test:])
        prev[avail]=mod[avail]
        use=(support>=8)&avail
        robust[use]=mod[use]
        row.update(k=k,test_n=n-test,seen=int(avail.sum()),seen8=int(use.sum()),
                   trained_hit=int((prev==future[test:]).sum()),
                   trained_hit8=int((robust==future[test:]).sum()))
        result.append(row)
        if row['unique']==n: break
        # A state one step later is the pair (old state, gap). The current
        # residue can be recovered by adding this gap to the old residue.
        # Reindexing pairs jointly never supplies counts, labels or a mode.
        if k<K:
            _,ctx=np.unique(ctx[:-1]*BASE+g[k:-1],return_inverse=True)
            if ctx.shape!=(n+K-k-1,): raise ValueError(ctx.shape)
    return result

def study(b,p,ntr):
    L=b*log(2)
    W=prod(primes_le(int(L/log(L))))
    results={}
    for mode,M in [('plain',1),('wheel',W),('tail',W*(2**(b//4)))]:
        rows=table(p,ntr,M)
        for i,row in enumerate(rows[1:]):
            prev=rows[i]
            if (row['unique']<prev['unique'] or row['oracle_hit']<prev['oracle_hit']
                or row['certain']<prev['certain'] or row['H']>prev['H']+1e-11):
                raise ArithmeticError("non-refinement")
        results[mode]=dict(M=M,rows=rows)
    return dict(b=b,n=len(p)-K-1,L=L,ntrain=ntr,test_start=ntr+K+1,modes=results)

def run(stage,b,n,folder,world):
    j=Journal(folder)
    p,ntr=block(b)
    # The short sieve and all scoring can be reconstructed from b alone.
    j.step('primes',[])
    result=study(b,p,ntr)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(world,b,result['n'],[(name,len(r['rows'])-1) for name,r in result['modes'].items()],flush=True)
