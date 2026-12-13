"""Independent samples of actual primes. Three different decoding rules."""
from core import *
from plan import *
from masks import describe, fastprime, threshold
from gaps import sample_primes
from math import gcd
from itertools import islice
from collections import Counter

def solution_stream(lo,hi,U,wheel=1024):
    """Generate values satisfying all lists. Small wheel, then scan. Early exit
    permits a cheap certificate of non-uniqueness. Exact even with the wheel cap.
    """
    M=1
    roots=[0]
    items=sorted(U.items(),key=lambda i:(len(i[1]),-i[0]))
    leftover=[]
    for p,v in items:
        if len(roots)*len(v)>wheel or (hi-lo)<=4*M:
            leftover.append((p,set(v)))
            continue
        inv=pow(M,-1,p)
        newM=M*p
        alt=[]
        for x in roots:
            for a in v:
                t=x+M*(((a-x)*inv)%p)
                if first_in(t,newM,lo)<hi: alt.append(t)
        roots=alt
        M=newM
        if not roots: return
    left=sorted(leftover,key=lambda i:len(i[1])/i[0])
    for t in roots:
        for y in range(first_in(t,M,lo),hi,M):
            for p,v in left:
                if y%p not in v: break
            else:
                yield y

def solve(S,X,z,mode,limit=2,range_check=False):
    """Exact list, capped at two only after filtering."""
    lo,hi=4*X,5*X
    if range_check or mode=='prime':
        lo=max(lo,max(S)+2*X)
        hi=min(hi,min(S)+3*X)
    U=constraints(S,z)
    if not all(lo-max(S)>p for p in U): raise ValueError("small primes")
    stream=solution_stream(lo,hi,U)
    if mode=='prime':
        stream=(y for y in stream if all(fastprime(y-t) for t in S))
    if limit is None: return sorted(stream)
    return list(islice(stream,limit))

def unique_threshold(S,X,z,mode,guess):
    cache={}
    def test(k):
        if k not in cache:
            r=solve(S[:k],X,z,mode)
            if len(r)<1: raise ArithmeticError("inconsistent")
            cache[k]=r
        return len(cache[k])==1
    # Search around theory then bisect. Do not pass in the true position.
    k=min(len(S),max(1,guess))
    if test(k):
        hi=k
        while hi>1 and test(hi-1):
            hi-=1
        lo=hi-1
    else:
        lo=k
        while lo<len(S) and not test(lo+1): lo+=1
        hi=lo+1
    if hi>len(S): return None
    return [hi,cache[hi][0],cache.get(lo,[])]

def generate(xs,rg,X,k):
    for x in xs:
        yield [x-p for p in sample_primes(2*X,X,k,rg)]

def predict(S,par):
    X=1<<par['b']
    z,L,ell=par["z"],par["L"],par["ell"]
    p=unique_threshold(S,X,z,"prime",round(L/ell))
    r=unique_threshold(S,X,z,"rough",round(L/log(2)))
    t=threshold(S,z,X,L)
    t=[t[0],t[2].unique(4*X,5*X)] if t else None
    return [p,r,t]

def score(folder,par):
    L,ell=par["L"],par["ell"]
    n=0
    ks=[[] for _ in range(3)]
    example=None
    for idx,(x,S,pred) in enumerate(zip(*(load_rows(folder/(f+'.gz')) for f in ('x','obs','pred')),strict=True)):
        n+=1
        prior=0
        for i,r in enumerate(pred):
            if r is None:
                prior=10**100
                continue
            k,y=r[:2]
            if k<prior or y!=x: raise ArithmeticError((x,pred))
            prior=k
            ks[i].append(k)
        if example is None and all(pred) and pred[0][0]<pred[1][0]<pred[2][0]:
            example=dict(index=idx,x=x,thresholds=pred)
    return dict(params=par,n=n,n_samples=par['indK'],thresholds=[describe(a) for a in ks],
                full_norm=describe(k*ell/L for k in ks[0]),
                rough_norm=describe(k*log(2)/L for k in ks[1]),
                single_norm=describe(k/(L*ell) for k in ks[2]),
                single_center=describe(k/L-ell for k in ks[2]),example=example)

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,'independent',b)
    j=Journal(folder)
    par=params(b)
    X=2**b
    rg=randgen(stage,'independent',b)
    emit(folder/'x.gz',(4*X+rg.getrandbits(b) for _ in range(n)))
    emit(folder/'obs.gz',generate(load_rows(folder/'x.gz'),rg,X,par['indK']))
    j.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',(predict(S,par) for S in load_rows(folder/'obs.gz')))
    j.step('forecast',['pred.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'independent',b,n,[(round(v['median'],2),v['n']) for v in result['thresholds']],flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'independent'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
