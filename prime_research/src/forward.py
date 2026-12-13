"""Blind forecasts on a short window of the sieve. Three physically separate
streams. The forecast iterator only consumes two binary arrays, never a center.
"""
from math import sqrt, exp, log
from collections import Counter, defaultdict
from statistics import mean
from core import primes_le, sieve, prime
from plan import *
import gmpy2
from flint import fmpz

FROZEN_MODEL=DATA/'forward_model.json'

def positions(bits):
    while bits:
        a=bits&(-bits)
        yield a.bit_length()
        bits-=a

def inputs(xs,par):
    H,z=par["H"],par["z"]
    P=primes_le(z)
    for x in xs:
        a=sieve(x-H+1,2*H,P)
        yield [sum(int(v)<<j for j,v in enumerate(reversed(a[:H]))),
               sum(int(v)<<j for j,v in enumerate(a[H:]))]

def truth(xs,par):
    """Separate oracle. FLINT proven primality on all uneliminated numbers.
    Verify the first displacement also against GMP, independently of mask code.
    """
    H=par["H"]
    # different cutoff from the z used in the observations
    P=primes_le(97)
    for x in xs:
        a=sieve(x+1,H,P)
        flags=sum(1<<i for i,v in enumerate(a) if v and fmpz(x+i+1).is_prime())
        g=int(gmpy2.next_prime(x))-x
        if min(H+1,g)!=next(positions(flags),H+1): raise ArithmeticError((x,g,flags))
        yield flags

def feature_keys(past,A,H,i):
    """Only pattern-internal features. Previous distance, local crowding, rank."""
    h=A[i]
    pre=h-(A[i-1] if i else 1-next(positions(past),1+H))
    post=(A[i+1] if i+1<len(A) else 1+H)-h
    k=min(5,len(A))
    rank=min(i,4)
    return [
        f"{k},{rank}",
        f"{k},{rank},{min(3,(h-1)*4//H)}",
        f"{k},{rank},{min(2,pre//4)},{min(2,post//4)},{min(3,past.bit_count())}",
    ]

def train():
    acc=defaultdict(lambda:[0,0])
    for b,n in schedule('dev','forward'):
        folder=dest("dev","forward",b)
        H=params(b)["H"]
        for (past,bits),label in zip(load_rows(folder/'obs.gz'),load_rows(folder/'labels.gz'),strict=True):
            goal=next(positions(label),0)
            A=list(positions(bits))
            for i,h in enumerate(A):
                for key in feature_keys(past,A,H,i):
                    acc[key][0]+=int(h==goal)
                    acc[key][1]+=1
    pack(FROZEN_MODEL,dict(sorted(acc.items())))

def guesses(obs,par,model,b,stage):
    H=par["H"]
    rng=randgen(stage,"forward",b,stream=1)
    for past,bits in obs:
        A=list(positions(bits))
        if not A:
            yield [0,0]
            continue
        def value(i):
            probability=.5
            for key,strength in zip(feature_keys(past,A,H,i),(10,120,150)):
                hits,total=model.get(key,(0,0))
                probability=(hits+strength*probability)/(total+strength)
            return probability
        yield [rng.choice(A),A[max(range(len(A)),key=value)]]

def ci_p(k,n):
    if not n: return None
    z=1.959963984540054
    p=k/n
    r=1+z*z/n
    mid=(p+z*z/(2*n))/r
    half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/r
    return dict(k=k,n=n,rate=p,low=mid-half,high=mid+half)

def paired(plus,minus,n):
    """Mean and descriptive 95% normal interval for paired Bernoulli differences."""
    d=(plus-minus)/n
    se=sqrt(max(0,(plus+minus)/n-d*d)/(n-1))
    return dict(plus=plus,minus=minus,n=n,diff=d,low=d-1.96*se,high=d+1.96*se)

def score(folder,par):
    theta=par["theta"]
    q=par["q"]
    H=par["H"]
    hits=Counter()
    gains=Counter()
    losses=Counter()
    freqs=Counter()
    dist=Counter()
    phits=Counter()
    n=within=multiple=0
    thinning=0.0
    byrank=defaultdict(lambda:[0,0,0])
    for (past,bits),(unif,learn),label in zip(*(load_rows(folder/(f+'.gz')) for f in ('obs','pred','labels')),strict=True):
        if label&(~bits): raise ValueError("prime outside survivor set")
        n+=1
        A=list(positions(bits))
        k=len(A)
        freqs[k]+=1
        goal=next(positions(label),-1)
        within+=int(goal>0)
        multiple+=int(label.bit_count()>1)
        if goal>0: dist[A.index(goal)+1]+=1
        thinning+=1-(1-theta)**k
        picks={"one":1,"first":A[0] if A else 0,"middle":A[(k-1)//2] if A else 0,
               "last":A[-1] if A else 0,"uniform":unif,"learned":learn}
        for name,h in picks.items():
            hit=goal==h
            hits[name]+=int(hit)
            gains[name]+=int(hit and goal!=picks['first'])
            losses[name]+=int(not hit and goal==picks['first'])
            if h and h in A: phits[name]+=theta*(1-theta)**A.index(h)
        hits['two']+=int(goal in A[:2])
        for j,h in enumerate(A):
            a=byrank[j+1]
            a[0]+=1
            a[1]+=int(bool(label&(1<<(h-1))))
            a[2]+=int(goal==h)
    pnon=1-freqs[0]/n
    lam=H*par['V']
    return dict(params=par,n=n,within=ci_p(within,n),multi=ci_p(multiple,n),
                counts=dict(sorted(freqs.items())),rank=dict(sorted(dist.items())),
                n_nonempty_prime_first=dict(sorted(byrank.items())),
                hits={s:ci_p(k,n) for s,k in hits.items()},
                conditional={s:ci_p(k,within) for s,k in hits.items()},
                versus_first={s:paired(gains[s],losses[s],n) for s in gains},
                thin_hit={s:p/n for s,p in phits.items()},thin_within=thinning/n,
                thin_cond={s:p/thinning for s,p in phits.items()},
                asym_hit=q*(1-exp(-lam)),asym_within=q*lam,
                asym_cond=(1-exp(-lam))/lam,q_times_nonempty=q*pnon)

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,"forward",b)
    journal=Journal(folder)
    par=params(b)
    X=2**b
    rg=randgen(stage,'forward',b)
    model=read(FROZEN_MODEL) if stage=='eval' else {}
    emit(folder/'x.gz',(X+rg.getrandbits(b) for _ in range(n)))
    emit(folder/'obs.gz',inputs(load_rows(folder/'x.gz'),par))
    journal.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',guesses(load_rows(folder/'obs.gz'),par,model,b,stage))
    journal.step('forecast',['pred.gz'])
    emit(folder/'labels.gz',truth(load_rows(folder/'x.gz'),par))
    journal.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    journal.step('score',['score.json'])
    print(stage,'forward',b,n,*[round(result['conditional'][s]['rate'],4) for s in ('first','last','learned')],
          round(result['thin_cond']['first'],4),round(result['asym_cond'],4),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='train': train()
    else:
        for b,n in schedule(sys.argv[1],'forward'):
            if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
