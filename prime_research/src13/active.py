"""V18. Recover an unknown x by querying primality at x-j, j in [1,X//2].
Only a callable from offsets to Booleans and the publicly known X reach the
algorithms. No primality labels for the future reach the trial code.
"""
from math import log, prod
from functools import lru_cache
from core import primes_le, singletons, next_exact, crt_step, first_in

@lru_cache(None)
def minimum(X):
    d, pp = 1, []
    for p in primes_le(4*X.bit_length()+32):
        pp.append(p)
        d *= p
        if d>=X: return tuple(pp)
    raise ArithmeticError

def independent(X):
    """Finite model. Density averaged over x and the past j, log-integral
    midpoint quadrature, plus a product of independent local factors.
    """
    pp = minimum(X)
    L = log(X)
    base = sum(1/(L+log(1+(i+.5)/128-(j+.5)/256))
               for i in range(128) for j in range(128))/128**2
    means = []
    for t in range(1,pp[-1]):
        means.append(prod(1-1/p for p in pp)
                     *prod(1+1/(p-t) for p in pp if p>t)/base)
    return dict(T=len(means),m=sum(means),var=sum(m*(m-1) for m in means),
                rate=base,maxmean=max(means))

def finish(X,marks):
    c=singletons(marks,len(marks)+1,X)
    if c.modulus < X: raise ArithmeticError
    x=c.unique(X,2*X)
    return dict(x=x, solved=[p for p,_ in c.used],
                future=next_exact(x,4,cap=100000,z=257))

def tight(X,ask,rng,cap):
    """Choose j to move all unsolved primes through P in every success.
    A finite version with f_p=p-1, using an exact uniform CRT sampler.
    This is NOT the staggered grid used for the asymptotic upper bound.
    """
    pp=minimum(X)
    U={p:list(range(p)) for p in pp}
    marks=[]
    trials=raw=reject=0
    H=X//2
    for t in range(1,pp[-1]):
        active=[p for p in pp if p>t]
        assert all(len(U[p])==p-t+1 for p in active)
        avoid=prod(p for p in pp if p<=t)
        x0,q0=0,1
        for p in pp:
            if p<=t: x0,q0=crt_step(x0,q0,U[p][0],p)
        # Work first with a subset of the unsolved primes. Leave the
        # most permissive constraints and the solved-prime wheel to rejection.
        early=[];rest=[]
        mod=1
        for p in active:
            if p==len(U[p]): continue
            if mod*p<=H//3: early.append(p);mod*=p
            else: rest.append(p)
        lifts=(H+mod-1)//mod
        coeff=[(mod//p)*pow(mod//p,-1,p) for p in early]
        from math import gcd
        while True:
            if trials>=cap or raw>=cap*2048:
                return dict(ok=False,n=trials,raw=raw,k=len(marks)),marks
            raw+=1
            u=sum(c*rng.choice(U[p]) for p,c in zip(early,coeff))%mod
            j=1+(u-1)%mod+mod*rng.randrange(lifts)
            if j>H or gcd(j-x0,avoid)!=1: continue
            if any(j%p not in U[p] for p in rest): continue
            trials+=1
            if ask(j): break
        marks.append(j)
        for p in active: U[p].remove(j%p)
    assert len(marks)==len(set(marks))==pp[-1]-1
    return dict(ok=True,n=trials,raw=raw,k=len(marks),**finish(X,marks)), marks

def passive(X,ask,rng,cap):
    """Couple two strategies. The presieved version skips queries answered
    by solved residues, and thus gets precisely the same positive stream.
    Both stop as soon as ANY solved-prime product reaches X.
    """
    from math import gcd
    pp=minimum(X)
    H=X//2
    k=raw=calls=0
    marks=[]
    x0=0
    mod=1
    others={}
    while raw<cap:
        j=rng.randrange(1,H+1)
        raw+=1
        if gcd(j-x0,mod)!=1: continue
        calls+=1
        if not ask(j): continue
        marks.append(j)
        k+=1
        for p in list(others):
            U=others[p]
            U.discard(j%p)
            if len(U)==1:
                x0,mod=crt_step(x0,mod,U.pop(),p)
                del others[p]
        p=k+1
        if primes_le(p)[-1]==p:
            U=set(range(p)).difference(j%p for j in marks)
            if len(U)==1: x0,mod=crt_step(x0,mod,U.pop(),p)
            else: others[p]=U
        if mod>=X:
            return dict(ok=True,n=calls,raw=raw,k=len(marks),**finish(X,marks)), marks
    return dict(ok=False,n=calls,raw=raw,k=k),marks
