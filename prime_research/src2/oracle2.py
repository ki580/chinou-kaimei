"""Ablation for the cost of observing an integer relative to a hidden origin.
For each probe save exactly the answer, without calling future prime labels in the
policy. Values: 0 for prime, positive least factor for composite, -1 for a
composite known to have no factor <=z when depth above z is no longer needed.
"""
from math import prod, log, ceil, exp
from collections import Counter
from plan import emit,load_rows,randgen,pack,Journal
from core import primes_le,sieve,first_in,crt_step,next_exact,v_product
from masks import describe,fastprime
from gaps import sample_primes,basic_gmp
from flint import fmpz
import gmpy2

def parameters(b):
    L=b*log(2)
    e=log(L)
    v=int(L/e)
    z=int(L*L)
    return dict(b=b,H=ceil(10*L),L=L,ell=e,w=int(L/e**3),v=v,z=z,B=L*v_product(v),
                K=L/e/log(log(4*(1<<b))/e),K2=L/e/log(log(z)/e))

def answer(y,z,full):
    for p in primes_le(z):
        if y%p==0: return p
    if fastprime(y): return 0
    if not full: return -1
    a=[(int(p),k) for p,k in fmpz(y).factor()]
    if prod(p**k for p,k in a)!=y or not all(fastprime(p) for p,k in a):
        raise ArithmeticError("uncertified factor")
    return min(p for p,k in a)

def live(x,par):
    """World generator. Only the world sees x. Stops before any unneeded large
    factorizations, without allowing this censoring to influence policy decisions."""
    z=par["z"]
    X=1<<par["b"]
    v=par["v"]
    assert X-par['H']>z
    V=prod(primes_le(v))
    phase=x%V
    both=[]
    for sign in [-1,1]:
        # The product below tracks ALL different factor names up to this point.
        # A policy skipping a known small multiple may miss an even smaller name,
        # so cover the entire high-factor product even without small factors.
        high=set()
        M=1
        labels=[]
        for i in range(1,par['H']+1):
            p=answer(x+sign*i,z,M<X)
            labels.append(p)
            if not p and sign==1: break
            if p>v and p not in high:
                high.add(p)
                M*=p
        both.append(labels)
    return [phase,*both]

def recover(b,H,v,phase,ask,mode,step=1):
    """A policy can call only ask(j); no access to the generator or x.
    mode='bit' observes just bool primality. 'full' and 'square' see only
    least-factor labels, 'hybrid' additionally recognises primes.
    A missing phase means no free residues, even for 2.
    """
    small=primes_le(v)
    X=1<<b
    if phase is None: a,M=0,1
    else: a,M=phase,prod(small)
    q=0
    for i in range(1,H+1):
        j=step*i
        if any(M%p==0 and (a+j)%p==0 for p in small): continue
        q+=1
        p=ask(j)
        if mode=='bit':
            if p: return [q,i,None,i,'prime']
            continue
        if mode=='hybrid' and p==0: return [q,i,None,i,'prime']
        if p<0: raise ValueError("attempt to access censored factor name")
        if p and M%p!=0:
            a,M=crt_step(a,M,-j,p)
            if M>=X:
                y=first_in(a,M,X)
                if not X<=y<2*X: raise ValueError('inconsistent')
                return [q,i,y,None,'CRT']
    return [q,H,None,None,'cap']

def predict(obs,par):
    phase,back,fwd=obs
    out={}
    def run(key,mode,known=True,w=None):
        step=1 if mode in ('hybrid','bit') else -1
        def query(j):
            p=fwd[j-1] if j>0 else back[-j-1]
            if mode=='bit': return p==0
            if mode=='square' and (p<0 or p>par["z"]): return 0
            return p
        result=recover(par['b'],par['H'],par["v"] if w is None else w,
                       phase if known else None,query,mode,step)
        out[key]=result
    run("cold","full",False,par["w"])
    run("learn","full",False)
    run("full","full")
    run("square","square")
    run("hybrid","hybrid")
    run("bit","bit")
    found={result[2] for result in out.values() if result[2] is not None}
    if len(found)>1: raise ArithmeticError("inconsistent CRT")
    if found:
        g=next_exact(found.pop(),cap=65536,test=fastprime)
        if not g: raise ValueError('cap')
        for item in out.values():
            if item[2] is not None: item[3]=g[0]
    return out

def score(folder,par):
    n=0
    costs={}
    events=Counter()
    hist={}
    gains=[]
    for x,pred,g in zip(*(load_rows(folder/(name+'.gz')) for name in ('x','pred','labels')),strict=True):
        n+=1
        if not fastprime(x+g): raise ArithmeticError("wrong validation prime")
        for name,(q,i,y,d,cause) in pred.items():
            if y is not None and y!=x: raise ArithmeticError('wrong CRT')
            if (cause=='cap')!=(d is None): raise ArithmeticError('inconsistent cap')
            if d is not None and d!=g: raise ArithmeticError('wrong displacement')
            if cause=='cap' and name in ('bit','hybrid') and g<=par['H']:
                raise ArithmeticError('missed prime')
            costs.setdefault(name,[]).append(q)
            events[(name,cause)]+=1
            hist.setdefault(name,[]).append(i)
        if pred['hybrid'][0]>pred['bit'][0]: raise ArithmeticError
        gains.append(pred['bit'][0]-pred['hybrid'][0])
    out={}
    for name,a in costs.items():
        scale=par["B" if name in ("bit","hybrid") else "K2" if name=="square" else "K"]
        out[name]=dict(queries_incl_caps=describe(a),hit=n-events[(name,'cap')],by_CRT=events[(name,'CRT')],
                       by_prime=events[(name,'prime')],span_incl_caps=describe(hist[name]),
                       mean_over_scale=sum(a)/n/scale,scale=scale)
    return dict(n=n,params=par,modes=out,saving=describe(gains))

def run(stage,b,n,folder,world):
    par=parameters(b)
    X=1<<b
    rg=randgen(stage,'v2_'+world,b)
    inputs=sample_primes(X,X,n,rg) if world=='oracle_prime' else (X+rg.randrange(X) for _ in range(n))
    j=Journal(folder)
    emit(folder/'x.gz',inputs)
    j.step('input',['x.gz'])
    emit(folder/'obs.gz',(live(x,par) for x in load_rows(folder/'x.gz')))
    j.step('world',['obs.gz'])
    emit(folder/'pred.gz',(predict(o,par) for o in load_rows(folder/'obs.gz')))
    j.step('policy',['pred.gz'])
    emit(folder/'labels.gz',(basic_gmp(x,1)[0] for x in load_rows(folder/'x.gz')))
    j.step('oracle',['labels.gz'])
    result=score(folder,par)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    print(world,b,n,[(k,round(r['queries_incl_caps']['avg'],3),r['hit']) for k,r in result['modes'].items()],flush=True)
