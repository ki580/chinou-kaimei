"""Remote pair counts only. No argument x is passed to the decoder.
The exact future, if requested, is evaluated only after coordinates are saved.
See note 28 for the asymptotic theorem (different parameters from this trial)."""
import ctypes,math,sys,time
from functools import lru_cache
from fractions import Fraction
import numpy as np
from plan import ROOT,DATA,digest,pack,read,emit,load_rows,randgen
from core import prime,next_exact,primes_le
from leading import small_primes,oddsegment,_odds

LIB=ROOT/('lab/countpairs.dll' if sys.platform=='win32' else 'lab/countpairs.so')
if LIB.exists() and sys.byteorder=='little':
    _lib=ctypes.CDLL(str(LIB))
    _pairs=_lib.countpairs
    _pairs.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p,
                     ctypes.c_uint32,ctypes.c_uint32,ctypes.c_void_p]
    _pairs.restype=None
else:_pairs=None
def sample(b,n,stage):
    X=1<<b
    rg=randgen(stage,'v6_mirrors',b)
    xs=[]
    # Uniform prime with replacement from [5X/4,7X/4).
    while len(xs)<n:
        x=X+X//4+2*rg.randrange(X//4)+1
        if prime(x): xs.append(x)
    return xs
def encode(x,d,widths,m,primes,native=True):
    assert x%2 and d%2==0 and m%2==0 and 0<m<=2**20
    assert all(w%128==0 and 0<w<2**32 for w in widths)
    assert list(widths)==sorted(widths)
    N=(widths[-1]+m)//2
    minus=oddsegment(x-d-2*(N-1),N,primes,native=native)[::-1]
    plus=oddsegment(x+d-m,N,primes,native=native)
    out=np.zeros((len(widths),m),np.uint32)
    if native and _pairs is not None:
        a=np.pad(np.packbits(minus,bitorder='little'),(0,16))
        b=np.pad(np.packbits(plus,bitorder='little'),(0,16))
        ns=np.array([w//128 for w in widths],np.uint32)
        _pairs(a.ctypes.data,b.ctypes.data,ns.ctypes.data,len(widths),m,out.ctypes.data)
    else:
        a=int.from_bytes(np.packbits(minus,bitorder='little'),'little')
        b=int.from_bytes(np.packbits(plus,bitorder='little'),'little')
        masks=[(1<<(w//2))-1 for w in widths]
        for j in range(1,m+1):
            v=(a>>((j+1)//2))&(b>>(m//2-j//2))
            for h,mask in enumerate(masks):
                out[h,j-1]=(v&mask).bit_count()
    return out

def join_crt(congruences):
    r,M=0,1
    for p,y in congruences:
        r+=M*(((y-r)*pow(M,-1,p))%p)
        M*=p
    return r,M
def correct(r,M,X):
    """Bounded-denominator rational reconstruction as in section 5 of 28."""
    D=math.isqrt(M//(8*X))
    if not D:return None
    z=Fraction(r,M).limit_denominator(D)
    if M%z.denominator:return None
    x=r-z.numerator*(M//z.denominator)
    return x if X<=x<2*X else None
def weight(p):
    return math.log1p(1/(p-2))

@lru_cache(maxsize=64)
def shape(b,m):
    # Work up to the first odd prime for which 2*3*...*p>2X.
    M=2
    ps=[]
    for p in primes_le(1009)[1:]:
        M*=p
        ps.append(p)
        if M>=2<<b: break
    assert M>=2<<b
    js=np.arange(1,m+1,dtype=np.int64)
    return [(p,weight(p),js%p,np.bincount(js%p,minlength=p).astype(float)) for p in ps]
def phases(obs,b,W):
    """Finite adaptation. A few passes; clip long positive tails.
    No coordinate-dependent prime table and no list of outcomes."""
    m=len(obs)
    L=b*math.log(2)
    z=np.log(np.maximum(obs,1.)*(L*L/W))
    sigma=L/math.sqrt(2*W)  # log-noise at density 2/L^2
    gamma=shape(b,m)
    guesses={}
    scores={}
    residual=z.copy()
    for turn in range(3):
        for p,w,r,c in gamma:
            if turn>0: residual[r==guesses[p]]+=w
            bkg=float(np.median(residual))
            # Normalized robust difference of costs under presence/absence.
            sd=math.hypot(sigma,.25*w/math.sqrt(math.log(p)/3))
            h=np.maximum(-1.3,np.minimum(1.6,(residual-bkg)/w))
            merit=np.bincount(r,weights=h,minlength=p)-.5*c
            merit*=w*w/(sd*sd)
            merit[0]=-np.inf
            a=int(np.argmax(merit))
            guesses[p]=a
            scores[p]=merit
            residual[r==a]-=w
    return guesses,scores,z

def list_crt(scores,X,beam):
    """Keep a bounded list. Never use primality to disambiguate coordinates."""
    cost=np.zeros(1)
    residues=np.ones(1,dtype=np.int64)
    M=2
    for p,v in scores.items():
        assert M*p<2**63
        ords=np.argsort(-v[1:],kind='stable')+1
        cand=(cost[:,None]+(v[ords[0]]-v[ords])).ravel()
        pos=np.argsort(cand,kind='stable')[:beam]
        old=residues[pos//len(ords)]
        shifts=ords[pos%len(ords)]
        residues=old+M*(((shifts-old%p)*pow(M,-1,p))%p)
        M*=p
        cost=cand[pos]
    assert M>=2*X
    return residues[(5*X//4<=residues)&(residues<7*X//4)]
def best_fit(xs,z):
    if len(xs)<2:return None if not len(xs) else int(xs[0])
    # Rescore at most 'beam' coordinates by known divisibility. Each candidate
    # is treated as an integer, without testing primality or future labels.
    m=len(z)
    d=np.tile(z,(len(xs),1))
    ix=np.arange(len(xs))
    for p in primes_le(251)[1:]:
        j=(xs-1)%p
        for i in range(0,m,p):
            take=(j+i)<m
            d[ix[take],j[take]+i]-=weight(p)
    d-=d.mean(axis=1,keepdims=True)
    return int(xs[np.argmin(np.sum(d*d,axis=1))])
def first_sieve(guess,cap=4096):
    for j in range(2,cap+1,2):
        if all((v+j)%p for p,v in guess.items()):return j
    return None
def forecast(obs,b,W,beam=128):
    X=1<<b
    guesses,scores,z=phases(obs,b,W)
    xs=list_crt(scores,X,beam)
    r,M=join_crt([(2,1),*guesses.items()])
    return dict(blind=best_fit(xs,z),simple=r if 5*X//4<=r<7*X//4 else None,
             nlist=len(xs),guard=first_sieve(guesses),residues=list(guesses.items()))
def verify(xs,results):
    tic=time.perf_counter()
    gaps=[next_exact(x,cap=100000,z=101)[0] for x in xs]
    labels_elapsed=time.perf_counter()-tic
    stats={}
    for key,preds in results.items():
        count={k:0 for k in ('simple_id','simple_fired','id','fired','raw_gap',
                            'perfect_sieve_gap','guard_gap','exact_gap','g2','g6')}
        nr={}
        errors=[]
        tic=time.perf_counter()
        for x,y,pred in zip(xs,gaps,preds,strict=True):
            good=pred['blind']==x
            count['id']+=good
            count['fired']+=pred['blind'] is not None
            count['simple_id']+=pred['simple']==x
            count['simple_fired']+=pred['simple'] is not None
            count['guard_gap']+=pred['guard']==y
            count['g2']+=y==2
            count['g6']+=y==6
            truth={p:x%p for p,r in pred['residues']}
            count['perfect_sieve_gap']+=first_sieve(truth)==y
            for p,r in pred['residues']:
                nr[p]=nr.get(p,0)+(r==truth[p])
            # Price this separately. These EXTRA tests give an exact gap only
            # conditional on the coordinate being right.
            z=pred['blind']
            gap=(next_exact(z,cap=100000,z=131)[0] if z is not None else None)
            count['raw_gap']+=gap==y
            count['exact_gap']+=good and gap==y
            if good:assert gap==y
            if not good and len(errors)<3: errors.append(dict(x=x,y=y,guess=z,gap=gap,
                 wrong=[p for p,r in pred['residues'] if truth[p]!=r]))
        stats[key]=dict(n=len(xs),**count,by_p=nr,examples=errors,
                       mean_list=sum(p['nlist'] for p in preds)/len(xs),
                       verify_s=time.perf_counter()-tic)
    return gaps,labels_elapsed,stats
def run(stage,b,n,wb,ms,folder):
    folder.mkdir(parents=True,exist_ok=True)
    tic=time.perf_counter()
    xs=sample(b,n,stage)
    d=1<<(b-3)
    widths=[1<<h for h in wb]
    assert widths[-1]+ms[-1]<d
    assert min(xs)-d-widths[-1]-ms[-1]>1<<b and max(xs)+d+widths[-1]<2<<b
    # These are the only observations passed to the predictor.
    primes=small_primes(math.isqrt(2<<b))[1:]
    setup=time.perf_counter()-tic
    buf=[]
    for i,x in enumerate(xs):
        buf.append(encode(x,d,widths,ms[-1],primes))
        if (i+1)%32==0:print('sensor',b,i+1,round(time.perf_counter()-tic,1),flush=True)
    out=np.stack(buf)
    np.save(folder/'sensor.npy',out)
    elapsed=time.perf_counter()-tic
    pack(folder/'sensor.json',dict(stage=stage,b=b,n=n,wb=wb,ms=ms,table_len=len(primes),
      sha256=digest(folder/'sensor.npy'),setup_s=setup,total_s=elapsed,
      strike_backend='cpp' if _odds else 'py',pairs_backend='cpp' if _pairs else 'py'))
    results={}
    times={}
    for i,W in enumerate(widths):
        for m in ms:
            key=f'w{wb[i]}_m{m}'
            t=time.perf_counter()
            results[key]=[forecast(row,b,W) for row in out[:,i,:m]]
            times[key]=time.perf_counter()-t
    emit(folder/'pred.gz',([key,rows] for key,rows in results.items()))
    sha=digest(folder/'pred.gz')
    pack(folder/'pred.json',dict(sha256=sha,seconds=times))
    gaps,elapsed,score=verify(xs,results)
    emit(folder/'check.gz',zip(xs,gaps))
    assert digest(folder/'pred.gz')==sha
    pack(folder/'check.json',dict(sha256=digest(folder/'check.gz'),seconds=elapsed))
    pack(folder/'score.json',score)
    for key,t in score.items():
        print(b,key,*[t[q] for q in ('simple_id','fired','id','guard_gap','raw_gap')],n,flush=True)
