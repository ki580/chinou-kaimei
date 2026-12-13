"""Test the rank correction on new disjoint ranges. All forecasts frozen before eval."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import platform, time, sys
from multiprocessing import get_context
from plan import ROOT, DATA, read, pack, emit, digest, load_rows, randgen
from rankshift import forecasts
from histories import proof, scores
from core import primes_le, sieve
import gmpy2, flint
import numpy as np

EVAL=[[74,65536],[137,4096],[277,6144],[521,1536],[877,384]]
DEV=[[59,512],[119,8],[414,4],[641,2]]
EXACT_TO=137
DIR=DATA/'v24'
FILES=['src/plan.py','src/core.py','src17/crossing.py','src17/histories.py','src19/rankshift.py','src19/batch24.py']
def plan():
    return dict(eval=EVAL,dev=DEV,seed='phase-study-2026-v1/24/input/{stage}/{b}/{index}',exact_to=EXACT_TO,
        versions=dict(flint=flint.__version__,gmpy=gmpy2.version(),numpy=np.__version__,python=platform.python_version()),
        sha256={f:digest(ROOT/f) for f in FILES},forecast='Mean score shift from pair singular series. Primary: MAE of linear R_i means vs independent across 50 cells (plus breakdown by b). Secondary: interpolated shift and independent-q crossing. No fitted parameters.')
def freeze():
    lock=plan()
    for b,n in EVAL:
        s=time.perf_counter()
        h=forecasts(b)
        path=DIR/'predict'/f'{b}.json'
        pack(path,h)
        lock[str(b)]=digest(path)
        print('frozen',b,h['maxk'],round(time.perf_counter()-s,2),[(round(z['linear']-z['base'],2),round(z['shift']-z['base'],2)) for z in h['curves'] if z['t']==0],flush=True)
    pack(DIR/'freeze.json',lock)
def valid(x,b):
    return gmpy2.is_prime(x,25) and (b>EXACT_TO or proof(x))
def sample(args):
    stage,b,k,L,i=args
    start=time.process_time()
    X=1<<b
    rng=randgen(stage,'24/input',b,i)
    n=0
    while True:
        x=rng.randrange(X+1,2*X,2)
        n+=1
        if valid(x,b):break
    H=int(1.35*k*(L+1))
    bases=primes_le(max(199,min(1500001,H//4)))
    y=gmpy2.mpz(x)
    s=[]
    left=1
    tests=0
    while len(s)<k:
        lo=x-left-H+1
        assert lo>X//2
        mask=sieve(lo,H,bases)
        for j in np.flatnonzero(np.frombuffer(mask,dtype=np.uint8)[::-1]):
            d=left+int(j)
            tests+=1
            if valid(y-d,b):
                s.append(d)
                if len(s)==k:break
        left+=H
    return dict(i=i,b=b,x=x,s=s,attempts=n,tests=tests),time.process_time()-start
def summarize(stage,model,n):
    b=model['b']; L=model['L']
    f=DIR/stage/f'{b}.jsonl.gz'
    observed=np.zeros((len(model['curves']),n),dtype=float)
    intervals=[]
    co=0
    for j,r in enumerate(load_rows(f)):
        assert r['i']==j and r['b']==b
        intervals.append((r['x']-r['s'][-1],r['x']))
        co+=r['tests']
        v=scores(b,r['s'])
        for i,z in enumerate(model['curves']):
            observed[i,j]=v[z['i']-1][1][z['m']]
    intervals.sort()
    assert j+1==n
    totals=dict(n=n,b=b,L=L,k=model['maxk'],tests=co,overlaps=sum(y[0]<=x[1] for x,y in zip(intervals,intervals[1:])),curves=[])
    for z,vals in zip(model['curves'],observed):
        a={k:v for k,v in z.items() if k!='rows'}
        a.update(mean=float(vals.mean()),se=float(vals.std(ddof=1)/np.sqrt(n)),var=float(vals.var(ddof=1)),prob=float(np.mean(vals>=L)))
        totals['curves'].append(a)
        if a['t']==0:
            print('test',b,a['i'],'mean−base,−linear,−shift,se; P,box,corrected', [round(a['mean']-a[w],4) for w in ('base','linear','shift')],[round(a[w],4) for w in ('se','prob','prob0','prob1')],flush=True)
    totals['mae']={w:float(np.mean([abs(r[w]-r['mean']) for r in totals['curves']])) for w in ('base','linear','shift')}
    totals['prob_mae']={w:float(np.mean([abs(r[w]-r['prob']) for r in totals['curves']])) for w in ('prob0','prob1')}
    totals['cov']=np.cov(observed).tolist()
    pack(DIR/stage/f'summary{b}.json',totals)
    print('report',b,totals['mae'],totals['prob_mae'],'overlaps',totals['overlaps'],flush=True)
def run(stage):
    folder=DIR/stage
    if stage=='eval':
        lock=read(DIR/'freeze.json')
        assert all(lock[k]==v for k,v in plan().items())
    with get_context('spawn').Pool(int(os.environ.get('WORKERS24','5'))) as pool:
        for b,n in (EVAL if stage=='eval' else DEV):
            f=DIR/'predict'/f'{b}.json'
            if stage=='eval':assert digest(f)==lock[str(b)]
            model=read(f) if stage=='eval' else forecasts(b,4096)
            dest=folder/f'{b}.jsonl.gz'
            log=folder/f'timing{b}.json'
            if stage=='eval' and log.exists() and read(log)['sha256']==digest(dest):
                summarize(stage,model,n)
                continue
            start=time.perf_counter()
            print('starting',b,n,model['maxk'],flush=True)
            total=0.
            def stream():
                nonlocal total
                params=((stage,b,model['maxk'],model['L'],j) for j in range(n))
                for i,(row,dt) in enumerate(pool.imap(sample,params,chunksize=(8 if b<100 else 1))):
                    assert row['i']==i
                    total+=dt
                    if (i+1)%max(16,n//16)==0:print(b,i+1,round(time.perf_counter()-start,3),flush=True)
                    yield row
            emit(dest,stream())
            rec=dict(elapsed=time.perf_counter()-start,cpu=total,sha256=digest(dest))
            print(rec,flush=True)
            pack(log,rec)
            summarize(stage,model,n)
if __name__=='__main__':
    for stage in sys.argv[1:]:
        if stage=='freeze':freeze()
        elif stage in ('dev','eval'):run(stage)
        elif stage=='report':
            for b,n in EVAL:summarize('eval',read(DIR/'predict'/f'{b}.json'),n)
        else:raise ValueError(stage)
