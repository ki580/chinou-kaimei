"""Rank-based prime count experiment. No primality labels in the predictions."""
from collections import Counter
from math import exp, log, log2, sqrt, gcd, prod
from time import process_time
import gmpy2
from critical import Means
from gaps import sample_primes
from masks import fastprime
from core import primes_le, v_product
from plan import Journal, emit,load_rows,pack,randgen

# "pack" retains floor(v/2) high random bits; "near" uses the lower quarter.
MOD=prod(primes_le(43))
V=v_product(43)

def config(b,world):
    kind,who,scheme=world.split('_')
    L=b*log(2)
    v=round(log2(L/2))
    M=1<<v
    u=(v+1)//2 if scheme=='pack' else 0
    n=(b//4 if scheme=='near' else b)-1
    w=v-u
    assert n-u>=w and w>0
    return dict(kind=kind,who=who,scheme=scheme,v=v,M=M,n=n,u=u,w=w,L=L,lam=2*M/L)

def blocks(cfg,b,groups,stage,world):
    X=1<<b
    rg=randgen(stage,'v4_'+world,b,0)
    masks=randgen(stage,'v4_'+world,b,1)
    for _ in range(groups):
        if cfg['who']=='prime':
            xs=list(sample_primes(X,X,2,rg))
        else:
            xs=[X+2*rg.randrange(X//2)+1 for _ in range(2)]
        Js=[sorted(masks.sample(range(cfg['u']+1,cfg['n']+1),cfg['w'])) for _ in range(2)]
        yield [xs,Js]

def candidates(x,J,kind,u):
    step=[0]
    for i in J:
        step.extend([a+(1<<i) for a in step])
    if kind=='add':
        for h in step:
            for r in range(1<<u):
                yield x+h+2*r
    elif kind=='xor':
        for h in step:
            for r in range(1<<u):
                yield x^h^(r<<1)
    else: raise ValueError(kind)

def forecast(x,J,cfg):
    # Probability of no hit over all ranks, with and without additional local data.
    k=0
    logfree=logall=0.
    for i,y in enumerate(candidates(x,J,cfg['kind'],cfg['u'])):
        if i==0: continue
        logall+=log(1-2/log(y))
        if gcd(MOD,y)==1:
            k+=1
            logfree+=log(1-1/(V*log(y)))
    return [exp(-cfg['lam']),exp(logall),exp(logfree),k]

def labels(x,J,cfg):
    return [i for i,y in enumerate(candidates(x,J,cfg['kind'],cfg['u']))
            if i and gmpy2.is_prime(y) and fastprime(y)]

def each(input_path,fn,cfg):
    for xs,Js in load_rows(input_path):
        yield [fn(x,J,cfg) for x in xs for J in Js]

def measurements(pred,hits,M,lam):
    N=len(hits)
    a=sum(i<M//2 for i in hits)
    trial=dict(count=N,empty=int(N==0),first_quarter=int(not hits or hits[0]>=M//4),
            first_half=int(a==0),first_three=int(not hits or hits[0]>=3*M//4),
            reciprocal=1/(N+1),H=log(N+1),pair=N*(N-1),triple=N*(N-1)*(N-2),
            A=a,B=N-a,AB=a*(N-a),ABcenter=(a-lam/2)*(N-a-lam/2),
            alive=pred[3],wheel_pred=pred[2],finite_pred=pred[1])
    for tag,q in zip(('limit','finite','wheel'),pred[:3]):
        trial['loss_'+tag]=(trial['empty']-q)**2
    trial['finite_gain']=trial['loss_limit']-trial['loss_finite']
    trial['wheel_gain']=trial['loss_finite']-trial['loss_wheel']
    return trial

def score(folder,cfg):
    M,lam=cfg['M'],cfg['lam']
    agg=Means()
    hist=Counter()
    prediction=dict(empty=exp(-lam),first_half=exp(-lam/2),first_quarter=exp(-lam/4),
                  first_three=exp(-lam*3/4),reciprocal=(1-exp(-lam))/lam,
                  count=lam,pair=lam**2,triple=lam**3,A=lam/2,B=lam/2,AB=lam**2/4,
                  ABcenter=0.)
    for pred,labels_ in zip(load_rows(folder/'pred.gz'),load_rows(folder/'labels.gz'),strict=True):
        assert len(pred)==len(labels_)==4
        four=[measurements(p,h,M,lam) for p,h in zip(pred,labels_)]
        hist.update(str(len(h)) for h in labels_)
        fields={k:sum(f[k] for f in four)/4 for k in four[0]}
        # Over independent groups, unbiased estimates of mean squared conditional bias.
        for k in ('empty','first_half','count','reciprocal'):
            a,b,c,d=[f[k]-prediction[k] for f in four]
            fields['sq_given_x_'+k]=(a*b+c*d)/2
            fields['sq_given_J_'+k]=(a*c+b*d)/2
            fields['sq_global_'+k]=(a*d+b*c)/2
        agg.add(fields)
    prob=exp(-lam)
    mass=0.
    for i in range(100):
        mass+=min(hist[str(i)]/(4*agg.n),prob)
        prob*=lam/(i+1)
    return dict(config=cfg,n_groups=agg.n,n=4*agg.n,expected=prediction,counts=hist,
                empirical_TV=1-mass,summary=agg.summary())

def run(stage,b,n,folder,world):
    cfg=config(b,world)
    j=Journal(folder)
    emit(folder/'input.gz',blocks(cfg,b,n,stage,world))
    j.step('sample',['input.gz'])
    emit(folder/'pred.gz',each(folder/'input.gz',forecast,cfg))
    j.step('predict',['pred.gz'])
    emit(folder/'labels.gz',each(folder/'input.gz',labels,cfg))
    j.step('test',['labels.gz'])
    res=score(folder,cfg)
    pack(folder/'score.json',res)
    j.step('score',['score.json'])
    vals=res['summary']['mean']
    print(stage,world,b,n,cfg['v'],*(round(x,5) for x in
          [cfg['lam'],vals['count'],res['expected']['empty'],vals['empty'],res['empirical_TV'],
           vals['sq_given_x_empty'],vals['sq_given_J_empty'],vals['wheel_gain'],process_time()]),flush=True)
