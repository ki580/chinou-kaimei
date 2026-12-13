"""Predict the next displacement by reading only residue information.
Separate generation of residue transcripts, lists, and certified evaluation.
No learned parameters. The future oracle is censored beyond the largest
submitted offset plus one. All scores including misses are unconditional.
"""
from math import prod,log,ceil,exp
from statistics import mean
from core import primes_le,sieve
from plan import Journal,pack,emit,load_rows,randgen
from masks import fastprime
import gmpy2

def specification(b):
    L=b*log(2)
    e=log(L)
    rate=sum(1/(L+log(1+(j+.5)/1024)) for j in range(1024))/1024
    plans={}
    gamma=.5772156649015329
    for tag,budget in [('half',L**.5),('four_fifths',L**.8),('near',L/e)]:
        ps=primes_le(ceil(4*budget)+50)
        M=1
        for i,p in enumerate(ps):
            if log(M*p)>budget: break
            M*=p
        else: raise ValueError
        for variant,primes in [('cut',primes_le(int(budget/2))),('fill',ps[:i])]:
            N=prod(primes)
            benefit=prod(p/(p-1) for p in primes)
            if log(N)>budget+1.e-10: raise ArithmeticError("overspend")
            plans[tag+'_'+variant]=dict(budget=budget,spent=log(N),M=N,primes=primes,
                leading=exp(gamma)*log(budget)/L,integrated=rate*benefit)
    plans['lowbits']=dict(budget=L**.8,spent=int(L**.8/log(2))*log(2),
                          M=1<<int(L**.8/log(2)),primes=[2],leading=2/L,integrated=2*rate)
    plans['fixed']=dict(budget=0,spent=0,M=1,primes=[],leading=1/L,integrated=rate)
    return dict(b=b,L=L,plans=plans)

def observation(x,par):
    return [x%p['M'] for p in par['plans'].values()]

def early(a,ps):
    j=0
    out=[]
    while len(out)<3:
        j+=1
        if all((a+j)%p for p in ps): out.append(j)
    return out

def guesses(obs,par):
    return [early(a,p["primes"]) for a,p in zip(obs,par['plans'].values(),strict=True)]

def label(x,H):
    # A GMP "definitely composite" is safe. A probable positive is never
    # accepted without the separate proof-capable FLINT check.
    tested=0
    for j,keep in enumerate(sieve(x+1,H,primes_le(127)),1):
        if keep:
            tested+=1
            if gmpy2.is_prime(x+j) and fastprime(x+j):
                return [j,H,tested]
    return [0,H,tested]

def wilson(h,n):
    v=h/n
    q=1.959963984540054
    d=(v+q*q/(2*n))/(1+q*q/n)
    r=q*(v*(1-v)/n+q*q/(4*n*n))**.5/(1+q*q/n)
    return [max(0,d-r),min(1,d+r)]

def score(folder,par):
    keys=list(par["plans"])
    raw={name:[0,0,0] for name in keys}
    ranges={name:[0,0,0] for name in keys}
    n=0
    oracle=0
    total=0
    differences={name:[0,0] for name in keys}
    for U,(g,H,count) in zip(load_rows(folder/'pred.gz'),load_rows(folder/'labels.gz'),strict=True):
        n+=1
        if H!=max(t[-1] for t in U) or not 0<=g<=H: raise ArithmeticError('wrong cap')
        total+=count
        oracle+=bool(g)
        for name,t in zip(keys,U,strict=True):
            if sorted(set(t))!=t or t[0]<1: raise ArithmeticError('bad candidates')
            if 0<g<=t[-1] and g not in t: raise ArithmeticError('discarded prime')
            if g in t: raw[name][t.index(g)]+=1
            for i,j in enumerate(t): ranges[name][i]+=j
            gain=(t[0]==g)-(U[-2][0]==g)
            if gain: differences[name][int(gain>0)]+=1
    results={}
    for name,counts in raw.items():
        pi=par['plans'][name]
        a,b=differences[name]
        p=pi['integrated']
        res=[]
        for i in range(1,4):
            h=sum(counts[:i])
            res.append(dict(k=i,hits=h,fraction=h/n,interval=wilson(h,n),
                            mean_h=ranges[name][i-1]/n,leading=i*pi['leading'],
                            finite=1-(1-p)**i))
        results[name]=dict(rank=counts,records=res,
                          paired_to_bits_loss_win=[a,b])
    return dict(n=n,params=par,actual_inside=oracle,survivor_checks=total,modes=results)

def run(stage,b,n,folder,world):
    j=Journal(folder)
    X=1<<b
    par=specification(b)
    rg=randgen(stage,'v2_budget',b)
    emit(folder/'x.gz',(X+rg.randrange(X) for _ in range(n)))
    emit(folder/'obs.gz',(observation(x,par) for x in load_rows(folder/'x.gz')))
    j.step('input',['x.gz','obs.gz'])
    emit(folder/'pred.gz',(guesses(o,par) for o in load_rows(folder/'obs.gz')))
    j.step('policy',['pred.gz'])
    emit(folder/'labels.gz',(label(x,max(t[-1] for t in U)) for x,U in
                   zip(load_rows(folder/'x.gz'),load_rows(folder/'pred.gz'),strict=True)))
    j.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(world,b,n,[round(r['records'][0]['fraction'],5) for r in result['modes'].values()],flush=True)
