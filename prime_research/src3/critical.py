"""Critical-window forecasts using visible coordinates only.

Each independent hidden prime x yields one record (base, J, gaps). base has
zeros at all hidden coordinates J. Its only fixed unasked digit is parity.
The complete small decision tree and the conditional predictions for each
potential leaf are computed before opening that sample's labels. Coordinates
are actual bit indices (least significant = 0).
"""
from math import log, log2, exp, expm1, sqrt, lgamma, prod
from collections import Counter
from functools import lru_cache
from time import process_time
import gmpy2
from core import history_offsets, primes_le, next_exact
from plan import randgen, emit, load_rows, pack, Journal
from gaps import sample_primes
from masks import fastprime

DEPTH = 5
PLUS = 3

def config(b, a):
    v0 = round((a+1)*log2(b*log(2)))
    w = v0+PLUS-1
    assert DEPTH<=w<b and a>=0
    return v0, w

def visible(x, a, scattered, w, rg):
    b=x.bit_length()-1
    J=sorted(rg.sample(range(1,b),w)) if scattered else list(range(1,1+w))
    past=[]
    y=x
    for _ in range(a):
        p=int(gmpy2.prev_prime(y))
        if not fastprime(p): raise ArithmeticError('unconfirmed predecessor')
        past.append(y-p)
        y=p
    return [x & ~sum(1<<j for j in J), J, past[::-1]]

def scatter_candidates(base, J):
    # Generate only the actual odd candidates. No concealed position as input.
    v=[base]
    for j in J:
        bit=1<<j
        v.extend([x+bit for x in v])
    return v

def positions(base, J, past):
    offsets=history_offsets(past)
    if len(J)>=9 and J==list(range(1,1+len(J))):
        M=1<<len(J)
        # y=base+2*i; simultaneous sieve over all required prime sites.
        mask=bytearray(b'\1')*M
        z = 313 if M<100000 else (2081 if M<1500000 else 8209)
        if base-offsets[-1]<=z: raise ValueError("small endpoint")
        for p in primes_le(z)[1:]:
            for h in offsets:
                j=((h-base)*((p+1)//2))%p
                if j<M:
                    mask[j::p]=bytes((M-1-j)//p+1)
        def viable():
            i=mask.find(b'\1')
            while i>=0:
                yield base+2*i
                i=mask.find(b'\1',i+1)
        v=viable()
    else:
        v=scatter_candidates(base,J)
    for y in v:
        # Probable-prime screens only REJECT. To assert consecutiveness, the
        # nearest probable predecessor is required to equal the prescribed one.
        if any(not gmpy2.is_prime(y-h) for h in offsets):
            continue
        if past:
            good=True
            for prev,h in zip(offsets,offsets[1:]):
                p=int(gmpy2.prev_prime(y-prev))
                if p==y-h: continue
                if p<y-h: raise ArithmeticError("lost prescribed prime")
                if not fastprime(p):
                    raise ArithmeticError('pseudoprime predecessor')
                good=False
                break
            if not good: continue
        if all(fastprime(y-h) for h in offsets):
            yield y

def verified_next(y):
    p=int(gmpy2.next_prime(y))
    if not fastprime(p): raise ArithmeticError('pseudoprime successor')
    return p-y

def tree(values, J, balance=True, depth=DEPTH):
    """Complete depth-limited decision tree, one tested coordinate per node.
    Each row stores the final bit path; shorter prefixes give all shallower
    experiments. At a constant node, tests may be filled in arbitrarily.
    """
    paths=[0]*len(values)
    nodes=[]
    def walk(I,available,d):
        if not d or not I: return
        if balance and len(I)>1:
            def key(j):
                return (abs(len(I)-2*sum((values[t]>>j)&1 for t in I)), -j)
            j=min(available,key=key)
        else:
            j=max(available)
        nodes.append(j)
        parts=[[],[]]
        for i in I:
            bit=(values[i]>>j)&1
            paths[i]=paths[i]*2+bit
            parts[bit].append(i)
        rest=[q for q in available if q!=j]
        for part in parts: walk(part,rest,d-1)
    walk(list(range(len(values))),J,depth)
    return paths,nodes

@lru_cache(maxsize=32768)
def singular(past):
    if not past: return 1.0
    offsets=history_offsets(past)
    d=len(offsets)
    return prod((1-len({h%p for h in offsets})/p)/(1-1/p)**d for p in primes_le(4096))

def predicted(obs):
    base,J,past=obs
    locations=list(positions(base,J,past))
    if not locations: raise ArithmeticError('empty parent')
    fixed,_=tree(locations,J,False)
    greedy,nodes=tree(locations,J)
    future=[verified_next(y) for y in locations]
    local_log=log(base+sum(1<<(i-1) for i in J))
    return [[y-base for y in locations],future,fixed,greedy,nodes,local_log,
            singular(tuple(past))]

def groups(paths, j):
    bag={}
    for i,path in enumerate(paths):
        bag.setdefault(path>>(DEPTH-j),[]).append(i)
    return list(bag.values())

def phi(lam):
    return -expm1(-lam)/lam if lam else 1.0

def capped(lam, slots):
    """E[min(Z,slots)]/mu for Z Poisson(mu), mu=lam*slots."""
    mu=lam*slots
    if mu==0: return 1.
    if mu<1e-7: return phi(mu) if slots==1 else 1.
    p=exp(-mu)
    expected=0.
    for i in range(slots):
        expected+=(slots-i)*p
        p*=mu/(i+1)
    return (slots-expected)/mu

class Means:
    def __init__(self):
        self.n=0
        self.sums=Counter()
        self.squares=Counter()
    def add(self,fields):
        self.n+=1
        self.sums.update(fields)
        self.squares.update({k:v*v for k,v in fields.items()})
    def summary(self):
        n=self.n
        mean={k:v/n for k,v in self.sums.items()}
        se={k:sqrt(max(0,self.squares[k]/n-v*v)/max(n-1,1)) for k,v in mean.items()}
        return dict(n=n,mean=mean,se=se)

def policy(paths,j,ng,xindex):
    cells=groups(paths,j)
    vote=unique=total_entropy=total_gap_entropy=0
    actual=None
    for candidates in cells:
        counter=Counter(ng[i] for i in candidates)
        k=len(candidates)
        mode=min(counter,key=lambda d:(-counter[d],d))
        vote+=counter[mode]
        unique+=int(k==1)
        total_entropy+=k*log(k)
        total_gap_entropy+=k*log(k)-sum(f*log(f) for f in counter.values())
        if xindex in candidates:
            actual=(k,int(candidates[0]==xindex),
                    int(ng[xindex]==ng[candidates[0]]),int(mode==ng[xindex]))
    k,id_ok,first_ok,mode_ok=actual
    N=len(ng)
    return dict(N=k,id=len(cells)/N,g_opt=vote/N,unique=unique/N,H_id=total_entropy/N,
                H_g=total_gap_entropy/N,extra=(vote-len(cells))/N,ID_hit=id_ok,
                g_first_hit=first_ok,g_mode_hit=mode_ok)

def score(folder,b,a,scatter):
    v0,w=config(b,a)
    metrics=[Means() for _ in range(DEPTH+1)]
    bins=[Counter() for _ in metrics]
    for x,obs,pred,true_g in zip(*(load_rows(folder/(file+'.gz'))
                                  for file in ('x','obs','pred','labels')),strict=True):
        base,J,past=obs
        shifts,ng,fixed,greedy,nodes,h,sig=pred
        truth=shifts.index(x-base)
        if ng[truth]!=true_g: raise ArithmeticError('incorrect label')
        if sig<=0: raise ArithmeticError('inadmissible observation')
        for j,m in enumerate(metrics):
            v=w+1-j
            D=1<<v
            c=D/h**(a+1)
            sil=exp(-sum(past)/h)
            lam=c*sil*sig
            fix=policy(fixed,j,ng,truth)
            ad=policy(greedy,j,ng,truth)
            K=1<<j
            N=len(ng)
            if any(policy_result['id']>policy_result['g_opt']+1e-14
                   for policy_result in [fix,ad]): raise ArithmeticError
            cap=min(1,K/N)
            if max(fix['id'],ad['id'])>cap+1e-14: raise ArithmeticError('capacity')
            vals={f'{tag}_{item}':v for tag,info in [('fix',fix),('ad',ad)] for item,v in info.items()}
            vals.update(parent_N=N,lam=lam,unique_pred=exp(-lam),parent_cap=cap,
                        cap_pred=capped(lam,K),limit_pred=min(1,1/lam),fixed_pred=phi(lam),
                        crude_fixed=phi(c),gain=ad['id']-fix['id'],cap_loss=cap-ad['id'],
                        cap_err=cap-capped(lam,K),id_err=fix['id']-phi(lam),
                        unique_err=fix['unique']-exp(-lam))
            u=int(fix['N']==1)
            excess=fix['N']-1
            bins[j][str(min(21,excess))]+=1
            for model,rate in [('constant',c),('span',c*sil),('shape',lam)]:
                vals['unique_brier_'+model]=(u-exp(-rate))**2
                vals['id_mse_'+model]=(1/(excess+1)-phi(rate))**2
                vals['nll_'+model]=rate-excess*log(rate)+lgamma(1+excess)
            for loss in ('unique_brier','id_mse','nll'):
                for competitor in ('constant','span'):
                    vals[f'{loss}_saved_vs_{competitor}']=vals[loss+'_'+competitor]-vals[loss+'_shape']
            m.add(vals)
    return dict(b=b,n=metrics[0].n,a=a,scattered=scatter,center=v0,w=w,
                depth=DEPTH,by_v={str(w+1-j):dict(m.summary(),excess=bins[j])
                                    for j,m in enumerate(metrics)})

def run(stage,b,n,folder,world):
    a=int(world[-1])
    scattered=world.startswith('scatter')
    v0,w=config(b,a)
    j=Journal(folder)
    rg=randgen(stage,'v3_'+world,b,0)
    sel=randgen(stage,'v3_'+world,b,1)
    X=1<<b
    emit(folder/'x.gz',sample_primes(X,X,n,rg))
    emit(folder/'obs.gz',(visible(x,a,scattered,w,sel) for x in load_rows(folder/'x.gz')))
    j.step('world',['x.gz','obs.gz'])
    emit(folder/'pred.gz',(predicted(obs) for obs in load_rows(folder/'obs.gz')))
    j.step('tree',['pred.gz'])
    emit(folder/'labels.gz',(next_exact(x,1,cap=100000,z=127,test=fastprime)[0]
                             for x in load_rows(folder/'x.gz')))
    j.step('oracle',['labels.gz'])
    result=score(folder,b,a,scattered)
    pack(folder/'score.json',result)
    j.step('score',['score.json'])
    row=result['by_v'][str(v0)]['mean']
    print(stage,world,b,n,v0,*(round(row[k],4) for k in
              ['fix_id','ad_id','parent_cap','fixed_pred','cap_pred','limit_pred','nll_saved_vs_constant']),
          round(process_time(),3),flush=True)
