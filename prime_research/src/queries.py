"""Measure one-bit queries at a uniformly chosen PRIME origin.
Record exactly the observation of theorem 5. The targeting policy sees no x.
"""
from plan import *
from core import *
from gaps import sample_primes, basic_gmp
from masks import describe, fastprime
from collections import Counter

def question(b):
    par=params(b)
    L,ell=par["L"],par["ell"]
    w=int(L/ell)
    z=int(L*ell**4)
    H=ceil(4*L)
    par.update(w0=w,z0=z,H0=H,B=L*v_product(w),Bz=L*v_product(z))
    return par

def observation(x,par):
    H,w,z=par["H0"],par["w0"],par["z0"]
    small=primes_le(w)
    phases=[x%p for p in small]
    ok=sieve(x-H,2*H+1,small)
    large={}
    for p in primes_le(z)[len(small):]:
        for j in range((H-x)%p,len(ok),p):
            if ok[j]: large.setdefault(j-H,[]).append(p)
    return [phases,sorted(large.items())]

def targets(obs,par,extended=False):
    phases,large=obs
    H,w=par['H0'],par['w0']
    rejected=set(j for j,P in large) if extended else set()
    phase=list(zip(primes_le(w),phases,strict=True))
    for j in range(1,2**(par['b']+1)+1):
        if j in rejected: continue
        if all((a+j)%p for p,a in phase): yield j

def query_policy(obs,par,oracle,extended=False):
    first=None
    for i,j in enumerate(targets(obs,par,extended),1):
        if first is None: first=j
        if oracle(j): return [first,j,i]
    raise ArithmeticError("Bertrand bound")

def simulate(xs,obs,par):
    for x,o in zip(xs,obs,strict=True):
        answers={}
        def oracle(j):
            if j not in answers: answers[j]=fastprime(x+j)
            return answers[j]
        yield [query_policy(o,par,oracle),query_policy(o,par,oracle,True)]

def score(folder,par):
    B=par['B']
    H=par["H0"]
    results=[[],[]]
    distances=[]
    extra=[]
    for x,o,forecast,g in zip(*(load_rows(folder/(f+'.gz')) for f in ('x','obs','pred','labels')),strict=True):
        distances.append(g)
        if not fastprime(x+g): raise ArithmeticError("GMP returned a composite")
        for i,(f,j,cost) in enumerate(forecast):
            if g!=j or (cost==1)!=(f==j): raise ArithmeticError("missed prime")
            results[i].append(cost)
        extra.append(sum(len(P) for j,P in o[1]))
        a=future_candidates(x,g,par['w0'])
        z=future_candidates(x,min(H,g),par['z0'])
        if len(a)!=forecast[0][2] or len(z)+sum(j>H for j in a)!=forecast[1][2]:
            raise ArithmeticError("wrong probe count")
    def features(a):
        n=len(a)
        return dict(calls=describe(a),first_hit=a.count(1),mean_over_B=sum(a)/n/B,
                    histogram=sorted(Counter(a).items()))
    return dict(n=len(distances),params=par,distance=describe(distances),outside=sum(g>H for g in distances),
                small=features(results[0]),extended=features(results[1]),
                extra_factors=describe(extra),saved=describe(a-b for a,b in zip(*results,strict=True)))

def run(stage,b,n):
    check_eval(stage)
    folder=dest(stage,'queries',b)
    j=Journal(folder)
    par=question(b)
    X=1<<b
    emit(folder/'x.gz',sample_primes(X,X,n,randgen(stage,'gaps',b)))
    emit(folder/'obs.gz',(observation(x,par) for x in load_rows(folder/'x.gz')))
    j.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',simulate(load_rows(folder/'x.gz'),load_rows(folder/'obs.gz'),par))
    j.step('policy_and_probes',['pred.gz'])
    emit(folder/'labels.gz',(basic_gmp(x,1)[0] for x in load_rows(folder/'x.gz')))
    j.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(stage,'queries',b,n,round(par["B"],3),round(result['small']['mean_over_B'],3),
          round(result['extended']['mean_over_B'],3),flush=True)

if __name__=='__main__':
    for b,n in schedule(sys.argv[1],'queries'):
        if len(sys.argv)==2 or str(b) in sys.argv[2:]: run(sys.argv[1],b,n)
