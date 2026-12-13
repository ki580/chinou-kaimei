"""Experiments using no past prime labels at all. Integer origins."""
from core import *
from plan import *
from statistics import mean, median
from math import exp
from flint import fmpz
import gmpy2

def fastprime(n): return bool(fmpz(n).is_prime())

def percentile(values,q):
    if not values: return None
    if not 0<=q<=1: raise ValueError
    a=sorted(values)
    i=q*(len(a)-1)
    j=min(len(a)-1,int(i)+1)
    return a[int(i)]+(i-int(i))*(a[j]-a[int(i)])

def describe(values):
    a=list(values)
    if not a: return None
    return dict(n=len(a),avg=mean(a),p05=percentile(a,.05),median=median(a),
                p95=percentile(a,.95),min=min(a),max=max(a))

def bits_to_offsets(c):
    return list(accumulate(c))

def deltas(arr):
    return [y-x for x,y in zip([0]+arr,arr)]

def threshold(S,z,X,L):
    # Obtain an upper bound with primes <= 3L+8. Re-scan the shorter prefix
    # with *every* modulus which can possibly become a singleton earlier.
    first=singleton_threshold(S,min(z,ceil(3*L)+8),X)
    if first is None: return singleton_threshold(S,z,X)
    return singleton_threshold(S[:first[0]],z,X)

def predict(obs,par):
    X=2**par["b"]
    H=par["H"]
    for c in obs:
        S=bits_to_offsets(c)
        t=threshold(S,par["z"],X,par["L"])
        if t is None:
            yield None
            continue
        i,h,C=t
        y=C.unique(X,2*X)
        if y is None: raise ArithmeticError
        fut=future_candidates(y,H,par["z"])
        # A short forecast is exact via a second step. A zero means outside.
        forecast=next((j for j in fut if fastprime(y+j)),0) if par['b']<=511 else None
        yield [i,h,y,fut,forecast,max(p for p,_ in C.used)]

def oracle(xs,par):
    H,z=par["H"],par["z"]
    for x in xs:
        P=primes_le(z)
        # Direct divisibility of the much shorter future, independent of sieve slices.
        A=[j for j in range(1,H+1) if all((x+j)%p for p in P)]
        if par['b']<=511:
            g=int(gmpy2.next_prime(x))-x
            if g>H: g=0
        else: g=None
        yield [A,g]

def score(folder,par):
    L,ell,V=par["L"],par["ell"],par["V"]
    n=known=positive=hit=baseline=0
    hist=[]
    counts=[]
    maxp=[]
    examples={}
    for x,c,pred,(A,g) in zip(*(load_rows(folder/(f+'.gz')) for f in ('x','obs','pred','labels')),strict=True):
        n+=1
        if g:
            positive+=1
            if g==A[0]: baseline+=1
        if pred is None: continue
        i,h,y,fut,forecast,pmax=pred
        if (x,A,g)!=(y,fut,forecast): raise ArithmeticError((x,pred,A,g))
        if g: hit+=1
        known+=1
        hist.append(h)
        counts.append(i)
        maxp.append(pmax)
        if g and g!=A[0] and 'mistake' not in examples:
            examples['mistake']=dict(index=n-1,x=x,g=g,candidates=A,obs_length=h,observations=i)
    return dict(params=par,n=n,known=known,positive=positive if par['b']<=511 else None,
                hit=hit,baseline=baseline,examples=examples,
                threshold_H=describe(hist),threshold_H_norm=describe(h/(L*ell*ell) for h in hist),
                threshold_k=describe(counts),threshold_k_norm=describe(k/(L*ell) for k in counts),
                max_prime=describe(maxp),iid_H=(L*(ell+0.5772156649015329))/V,
                empirical_cdf={str(u):sum(t<=u*L*ell*ell for t in hist)/n for u in (2,3,3.5,4,4.5,5,6,7,8,10)})

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,"mask",b)
    j=Journal(folder)
    par=params(b)
    X=2**b
    rg=randgen(stage,"mask",b)
    emit(folder/'x.gz',(X+rg.getrandbits(b) for _ in range(n)))
    emit(folder/'obs.gz',(deltas(past_offsets(x,par["maskH"],par["z"])) for x in load_rows(folder/'x.gz')))
    j.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',predict(load_rows(folder/'obs.gz'),par))
    j.step('forecast',['pred.gz'])
    emit(folder/'labels.gz',oracle(load_rows(folder/'x.gz'),par))
    j.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'mask',b,n,result['known'],round(result['threshold_H_norm']['median'],4),
          round(result['threshold_k_norm']['median'],4),result['positive'],result['hit'],flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'mask'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
