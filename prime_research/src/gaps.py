"""Recover unseen prime origins from chronological consecutive gaps.
Generate the real past by proven primality tests. Forecast with no label feed.
"""
from core import *
from plan import *
from masks import describe, fastprime, threshold
from lattice import recover
from flint import fmpz
import gmpy2
from collections import Counter,defaultdict

def sample_primes(lo,width,n,rg):
    for _ in range(n):
        while True:
            x=lo+rg.randrange(width)
            if gmpy2.is_prime(x) and fastprime(x): break
        yield x

def consecutive(x,k):
    """Exactly k gaps ending at x. A whole backward scan with a presieve."""
    out=[]
    step=ceil((k+4)*log(x)*1.4)
    y=x
    while len(out)<k:
        start=max(2,y-step)
        if start>=y: raise ArithmeticError("insufficient history")
        mask=sieve(start,y-start,primes_le(293))
        prev=x if not out else anchor
        for j,v in enumerate(reversed(mask),1):
            if v and fastprime(y-j):
                out.append(prev-(y-j))
                prev=y-j
                if len(out)==k: break
        anchor=prev
        y=start
    return out[::-1]

def horizons(par):
    L,ell=par["L"],par["ell"]
    return dict(info=ceil(L/ell),L=ceil(L),half=ceil(.5*L*ell),
                coupon=ceil(L*ell),long=par["gapK"])

def basic_gmp(y,r=3):
    v=[]
    n=y
    for i in range(r):
        n=int(gmpy2.next_prime(n))
        v.append(n-y)
    return v

def phase_guess(C):
    j=1
    while any((a+j)%p==0 for p,a in C.used):
        j+=1
    return j

def one_history(gaps,par,full=True):
    X=2**par['b']
    z=ceil(8*par["L"])+5
    S=history_offsets(gaps)
    if X-S[-1]<=z: raise ValueError("small number in history")
    t=threshold(S,len(S)+1,X,par["L"])
    if t is not None:
        i,h,C=t
        t=[i-1,h,C.unique(X,2*X)]
    results={}
    seen={}
    def future(y):
        if y not in seen: seen[y]=next_exact(y,3,cap=8192,z=101,test=fastprime)
        return seen[y]
    for name,k in horizons(par).items():
        T=S[:1+k]
        C=singletons(T,max(z,len(T)+1))
        guess=phase_guess(C)
        u=C.unique(X,2*X)
        if u is not None:
            results[name]=['single',guess,u,future(u),1,1]
            continue
        if not full:
            results[name]=['skip',guess,None,None,None,None]
            continue
        U=constraints(T,z)
        values=crt_list(X,2*X,U,4096)
        method='branch'
        if values is None:
            method='lll'
            values,cert=recover(X,2*X,U,max_dim=16,tries=2)
        if values is None:
            results[name]=['limit',guess,None,None,None,None]
            continue
        xs=exact_origins(T,values,test=fastprime)
        if not xs: raise ArithmeticError("No origin")
        a={future(y) for y in xs}
        results[name]=[method,guess,xs[0] if len(xs)==1 else None,
                       a.pop() if len(a)==1 else None,len(values),len(xs)]
    return [t,results]

def oracle(xs): 
    for x in xs:
        v=basic_gmp(x)
        # Independently ensure every claimed future prime is proven prime.
        if not all(fastprime(x+t) for t in v): raise ArithmeticError("oracle mismatch")
        yield v

def score(folder,par):
    L,ell=par['L'],par['ell']
    hist=[]
    counts=[]
    methods=defaultdict(Counter)
    known=Counter()
    guessed=Counter()
    pred=Counter()
    examples={}
    prev=two=n=0
    for idx,(x,gaps,(t,results),expected) in enumerate(zip(*(load_rows(folder/(f+'.gz')) for f in ('x','obs','pred','labels')),strict=True)):
        n+=1
        if t is not None:
            k,h,u=t
            if u!=x: raise ArithmeticError("singleton")
            hist.append(h)
            counts.append(k)
        prev+=int(gaps[-1]==expected[0])
        two+=int(2==expected[0])
        for name,(method,guess,u,forecast,nvalues,norig) in results.items():
            if u is not None and u!=x: raise ArithmeticError((idx,name,'bad localization'))
            if forecast is not None and forecast!=expected: raise ArithmeticError((idx,name,'bad forecast'))
            methods[name][method]+=1
            known[name]+=int(u is not None)
            guessed[name]+=int(guess==expected[0])
            pred[name]+=int(forecast is not None)
            key='rare' if norig and norig>1 and forecast else method
            if key not in examples and forecast is not None:
                examples[key]=dict(index=idx,x=x,level=name,gaps=gaps[-horizons(par)[name]:],
                                   forecast=forecast,nvalues=nvalues,norig=norig)
    return dict(params=par,n=n,known_threshold=len(hist),
                threshold_H=describe(hist),threshold_k=describe(counts),
                threshold_k_norm=describe(k/(L*ell) for k in counts),
                threshold_k_center=describe(k/L-ell for k in counts),
                lag_hit=prev,two_hit=two,levels=horizons(par),methods=methods,
                recovered=known,phase_hit=guessed,hit_three=pred,examples=examples)

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,'gaps',b)
    j=Journal(folder)
    par=params(b)
    X=2**b
    rg=randgen(stage,"gaps",b)
    emit(folder/'x.gz',sample_primes(X,X,n,rg))
    emit(folder/'obs.gz',(consecutive(x,par["gapK"]) for x in load_rows(folder/'x.gz')))
    j.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',(one_history(g,par) for g in load_rows(folder/'obs.gz')))
    j.step('forecast',['pred.gz'])
    emit(folder/'labels.gz',oracle(load_rows(folder/'x.gz')))
    j.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'gaps',b,n,result['known_threshold'],round(result['threshold_k_norm']['median'],4),
          result['recovered'],result['phase_hit'],flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'gaps'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
