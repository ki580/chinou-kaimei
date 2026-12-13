"""Forward prediction of shifted counts. First observe one set of positions;
then forecast, close the prediction file, and sieve a disjoint set of positions.
See proofs/26_recurrence.md. The optional local DLL only marks segments."""
import ctypes, itertools, sys, time, math
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.signal import fftconvolve
from plan import ROOT, randgen, digest, pack, read

LIB=ROOT/('lab/strike.dll' if sys.platform=='win32' else 'lab/strike.so')
if LIB.exists():
    _lib=ctypes.CDLL(str(LIB))
    _odds=_lib.odds
    _odds.argtypes=[ctypes.c_uint64,ctypes.c_uint64,ctypes.c_void_p,
                    ctypes.c_void_p,ctypes.c_uint32]
    _odds.restype=None
else: _odds=None

names=('prime','twin','near8')
def small_primes(maximum):
    b=np.ones(maximum+1,dtype=bool)
    b[:2]=False
    for i in range(2,math.isqrt(maximum)+1):
        if b[i]: b[i*i::i]=False
    return np.flatnonzero(b).astype(np.uint32)
def oddsegment(lo,length,primes,native=True):
    assert lo%2 and lo>=1 and length>0 and primes.dtype==np.uint32 and primes.flags.c_contiguous
    p=np.empty(length,dtype=np.uint8)
    if native and _odds is not None:
        _odds(lo,length,p.ctypes.data,primes.ctypes.data,len(primes))
    else:
        p.fill(1)
        if lo==1: p[0]=0
        for pv in primes:
            q=int(pv)
            if q*q>lo+2*(length-1): break
            start=max(q*q,((lo+q-1)//q)*q)
            if not start%2: start+=q
            p[(start-lo)//2::q]=0
    return p

def schedule(stage,b,hbits,n):
    X=1<<b
    H=1<<hbits
    B=4*H
    D=math.isqrt(H)
    R=round(H**(1/3))
    if R**3>H: R-=1
    assert 2*D*R<=H
    h0=X//2+2*(((b+271)*199)%(X//1024))
    slots=3*X//(16*8*H)
    rng=randgen(stage,'v5_offsets',b)
    pairs=sorted(rng.sample(range(slots//2),n//2))
    out=[[],[]]
    for pair in pairs:
        pick=rng.randrange(2)
        for s in (0,1): out[s].append(X+X//16+(2*pair+(pick^s))*8*H)
    assert len(set(out[0]+out[1]))==n
    assert min(out[0]+out[1])-8>X and max(out[0]+out[1])+h0+B+H<2*X
    # Each first segment [lo-7,lo+B) and second segment
    # [lo+h0-H+1,lo+h0+H+B) has a separate guard block.
    assert max(out[0]+out[1])+B<min(out[0]+out[1])+h0-H
    return dict(stage=stage,b=b,X=X,H=H,B=B,D=D,R=R,h0=h0,obs=out[0],check=out[1])

def block(lo,cfg,primes):
    B,H,h0=cfg['B'],cfg['H'],cfg['h0']
    a=oddsegment(lo-7,B//2+4,primes)
    y=oddsegment(lo+h0-H+1,B//2+H,primes)
    target=fft.rfft(y.astype(float))
    # Wiener-Khinchin cross-correlations. For lags 0,...,H-1 all
    # anchors + lag indices lie in y, so there is no cyclic wraparound.
    counts=[]
    den=[]
    resid=0.
    g=a[4:]
    for x in (g,g*a[3:-1],g*(a[:-4]|a[1:-3]|a[2:-2]|a[3:-1])):
        den.append(int(x.sum()))
        freq=fft.rfft(x.astype(float),n=len(y))
        cc=fft.irfft(target*freq.conj(),n=len(y))[:H]
        r=np.rint(cc)
        resid=max(resid,float(np.max(np.abs(r-cc))))
        assert r.min()>=0 and r.max()<=den[-1] and resid<1e-6
        counts.append(r.astype(np.int64))
    return np.array(counts),np.array(den),resid

def collect(cfg,mode,folder):
    tic=time.perf_counter()
    primes=small_primes(math.isqrt(2*cfg['X']))[1:]
    H=cfg['H']
    out=np.zeros((len(names),H),dtype=np.int64)
    norm=np.zeros(len(names))
    maxround=0.
    types=np.zeros((len(names),5))
    denoms=[]
    for i,lo in enumerate(cfg[mode]):
        c,a,e=block(lo,cfg,primes)
        maxround=max(e,maxround)
        out+=c
        denoms.append([int(x) for x in a])
        norm+=a/math.log(lo+cfg['h0']+cfg['B']/2)
        if (i+1)%128==0: print(mode,cfg['b'],i+1,round(time.perf_counter()-tic,1),flush=True)
    assert out.max()<2**32 and np.all(norm)
    # No outcome for a check position is generated in the observation pass.
    # Last D lags of obs cannot enter any forecast; zero them explicitly.
    if mode=='obs':
        D=cfg['D']
        out[:,H-(D+1)//2:]=0
    else: out=out[:,H//2:]
    path=folder/(mode+'.npy')
    np.save(path,out.astype(np.uint32))
    elapsed=time.perf_counter()-tic
    pack(folder/(mode+'.json'),dict(sha256=digest(path),denoms=denoms,norm=norm.tolist(),
         max_rounding_residual=maxround,elapsed_s=elapsed,backend='cpp' if _odds else 'python'))
    return out/norm[:,None]

def mu_table(r):
    mu=np.ones(r+1,dtype=np.int64)
    for p in map(int,small_primes(r)):
        mu[p::p]*=-1
        mu[p*p::p*p]=0
    return mu

def taps(D,R):
    # Use the positive C^7 unit-mass sin^8 taper for the finite experiment.
    # The support, moments used and polynomial decay are sufficient when R<=H^(1/3).
    ds=np.arange(0,2*R*D+1,2)
    K=np.zeros(ds.size)
    mu=mu_table(R)
    for q in range(1,R+1):
        idx=slice(q*D//2+1,q*D)
        d=ds[idx]
        c=np.zeros(d.size)
        for r in range(1,q+1):
            if q%r==0 and mu[q//r]:
                c[d%r==0]+=r*mu[q//r]
        K[idx]+=c*np.sin(np.pi*(d/(q*D)-1))**8*128/(35*q*D)
    return K

def forward(v,K,outdim):
    # In the natural (even h) array no renormalization is needed. The missing
    # odd shifts have exactly zero counts. The computation is strictly causal.
    return fftconvolve(v,K[None,:],axes=-1,mode='full')[:,v.shape[1]-outdim:v.shape[1]]

def series(offsets,h0,H,primes):
    # S(offsets), S(offsets U {h}) at h=h0+2j, cutoff supplied in primes.
    # For each p multiply a common off-resonance factor and update residue classes.
    base=1.
    mult=1.
    out=np.ones(H)
    for elem in primes:
        p=int(elem)
        z=set(a%p for a in offsets)
        k=len(z)
        if k==p: return 0.,np.zeros(H)
        orig=(1-k/p)/(1-1/p)**len(offsets)
        base*=orig
        yes=1/(1-1/p)
        if p==2:
            assert h0%2==0 and 0 in z
            mult*=yes
            continue
        if k==p-1:
            miss=next(a for a in range(p) if a not in z)
            out[((miss-h0)*((p+1)//2))%p::p]=0.
            mult*=yes
        else:
            no=(p-k-1)/(p-k)*yes
            mult*=no
            for a in z: out[((a-h0)*((p+1)//2))%p::p]*=yes/no
    return base,out*(base*mult)
def hardy(cfg,cutoff=100003):
    # h ranges from h0-H to h0+H-2. Use the geometric center of the
    # allowed anchor region for the IE log factor. No fitted coefficient.
    H=cfg['H']
    log0=math.log(cfg['X']*(1+5/32))
    primes=small_primes(cutoff)
    dn=np.zeros(3)
    up=np.zeros((3,H))
    for n in range(5):
        for z in itertools.combinations((-2,-4,-6,-8),n):
            offs=(0,)+z
            a,b=series(offs,cfg['h0']-H,H,primes)
            if not z: up[0]=b; dn[0]=a
            if z==(-2,): up[1]=b; dn[1]=a
            if z:
                w=(-1)**(n+1)/log0**n
                up[2]+=w*b
                dn[2]+=w*a
    return up/dn[:,None]

def forecast(cfg,obs):
    H,D,R=cfg['H'],cfg['D'],cfg['R']
    K=taps(D,R)
    # K starts after D, measured in integer (not even-shift) units.
    assert np.max(np.abs(K[:D//2+1]))==0
    pred=forward(obs,K,H//2)
    sav=dict(law=pred,parity=np.full_like(pred,2.))
    # Arithmetic baseline computed separately. The linear filter never
    # receives the factorization of h or any anchor labels or coordinates.
    hp=hardy(cfg)
    sav['hl']=hp[:,H//2:]
    sav['hlplus']=sav['hl']+forward(obs-hp,K,H//2)
    # Non-arithmetic averaging with the same first taper
    k1=taps(D,1)
    sav['mean']=2*forward(obs,k1,H//2)
    return sav

def stats(y,z):
    diff=y-z
    return dict(n=len(y),target_mean=float(y.mean()),forecast_mean=float(z.mean()),
          mae=float(np.mean(abs(diff))),rmse=float(np.sqrt(np.mean(diff**2))),
          r_sq=float(1-np.sum(diff**2)/np.sum((y-y.mean())**2)),
          p99=float(np.quantile(abs(diff),.99)),worst=float(np.max(abs(diff))),
          negatives=int(np.count_nonzero(z<0)))
def score(y,forecasts,cfg):
    result={}
    for i,label in enumerate(names):
        result[label]={}
        for k,z in forecasts.items():
            row=stats(y[i],z[i])
            index=int(np.argmax(abs(y[i]-z[i])))
            row['worst_h']=int(cfg['h0']+2*index)
            row['worst_target']=float(y[i,index])
            row['worst_forecast']=float(z[i,index])
            result[label][k]=row
    return result
def run(cfg,folder):
    folder.mkdir(exist_ok=True,parents=True)
    pack(folder/'schedule.json',cfg)
    obs=collect(cfg,'obs',folder)
    tic=time.perf_counter()
    fs=forecast(cfg,obs)
    sha={}
    # Float64 files save numerical predictions, including those that are negative.
    for k,v in fs.items():
        if k=='parity': continue
        np.save(folder/(k+'.npy'),v)
        sha[k]=digest(folder/(k+'.npy'))
    pack(folder/'prediction.json',dict(sha256=sha,elapsed_s=time.perf_counter()-tic))
    # Only after the saved forecast do we request the other positions.
    y=collect(cfg,'check',folder)
    for k in sha: assert digest(folder/(k+'.npy'))==sha[k]
    sc=score(y,fs,cfg)
    pack(folder/'score.json',sc)
    for k in sc:
        print(cfg['stage'],cfg['b'],k,'rmse',*(f'{x}={v["rmse"]:.6g}' for x,v in sc[k].items()),flush=True)
