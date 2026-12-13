"""Frozen independent-box forecast, then disjoint tests on actual prime histories."""
import os
for env in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[env]='1'
from pathlib import Path
from plan import ROOT, DATA, read, pack, digest, emit, load_rows
from crossing import predict
from histories import sample, LIMIT, EXACT_TO
import numpy as np
import gmpy2, flint
import sys, platform, time, math, json
from collections import Counter
from multiprocessing import get_context

DIR=DATA/'v22'
EVAL=[[59,8192],[76,4096],[119,2048],[163,1536],[197,1024],[414,768],[641,384]]
DEV=[[43,40],[80,12],[123,2],[234,6]]
FILES=['src/plan.py','src/core.py','src17/crossing.py','src17/histories.py','src17/batch22.py']
def plan():
    return dict(sha256={f:digest(ROOT/f) for f in FILES},dev=DEV,eval=EVAL,limit=LIMIT,exact_to=EXACT_TO,
        seed='phase-study-2026-v1/22/input/{stage}/{b}/{index}',
        hypothesis='At k_i+t*scale, crossing fractions converge to Phi(t). Compare to finite independent boxes, no fitted parameters. R2 decoder: capped explicit enumeration at first crossing, count failures. Truth labels by FLINT proof to exact_to, PRP above.', 
        versions=dict(flint=flint.__version__,gmpy=gmpy2.version(),numpy=np.__version__,python=platform.python_version()))
def freeze():
    lock=plan()
    for b,n in EVAL:
        model=predict(b)
        file=DIR/'predict'/f'{b}.json'
        pack(file,model)
        lock[str(b)]=digest(file)
        print(b,model['maxk'],[(z['center'],z['scale'],[round(e['box'],4) for e in z['curve']]) for z in model['models']],flush=True)
    pack(DIR/'freeze.json',lock)
def report(folder,b,model):
    a=list(load_rows(folder/f'{b}.jsonl.gz'))
    n=len(a)
    w=sorted((z['x']-z['s'][-1],z['x']+z['g']) for z in a)
    overlaps=sum(y[0]<=x[1] for x,y in zip(w,w[1:]))
    counts=Counter(z.get('list',{}).get('state','censored') for z in a)
    out=dict(b=b,n=n,overlaps=overlaps,history=sum(len(z['s']) for z in a),
             rejected_prp=sum(z['history_trials']-len(z['s']) for z in a),
             counts=counts,crt=sum('crt' in z for z in a),costmax=max(z.get('list',{}).get('cost',0) for z in a),
             costmedian=float(np.median([z.get('list',{}).get('cost',0) for z in a])),
             ties_before_test=sum(z.get('list',{}).get('list',0)>1 for z in a),
             first_cap=next((z['i'] for z in a if z.get('list',{}).get('state')=='cap'),None),scores=[])
    print(b,n,counts,'crt',out['crt'],'overlaps',overlaps,'max',out['costmax'],'median',out['costmedian'],flush=True)
    for i,h in enumerate(model['models']):
        k=[z['k'+str(i+1)] for z in a if z['k'+str(i+1)] is not None]
        c=h['center']; sd=h['scale']
        score=dict(center=c,scale=sd,median=float(np.median(k)),mean_hit=float(np.mean(k)),sd_hit=float(np.std(k)),censored=n-len(k),rows=[])
        for j,p in enumerate(h['curve']):
            val=np.array([z['vals'][i][j] for z in a])
            act=sum(x<=p['m'] for x in k)/n
            assert np.mean(val>=model['L'])==act
            score['rows'].append(dict(**p,actual=act,real_mean=float(val.mean()),real_variance=float(val.var()),normal_error=act-p['normal'],box_error=act-p['box']))
        print(i+1,c,round(score['median'],1),round(score['sd_hit']/sd,2),[(round(r['actual'],3),round(r['box_error'],3)) for r in score['rows']],flush=True)
        out['scores'].append(score)
    pack(folder/f'summary{b}.json',out)
def run(stage):
    folder=DIR/stage
    if stage=='eval':
        lock=read(DIR/'freeze.json')
        assert all(lock[k]==v for k,v in plan().items())
    with get_context('spawn').Pool(int(os.environ.get('WORKERS22','5'))) as pool:
        for b,n in (EVAL if stage=='eval' else DEV):
            f=DIR/'predict'/f'{b}.json'
            if stage=='eval':
                assert digest(f)==lock[str(b)]
            model=read(f) if stage=='eval' else predict(b,4096)
            dest=folder/f'{b}.jsonl.gz'
            logs=folder/f'timing{b}.json'
            if stage=='eval' and logs.exists() and read(logs)['sha256']==digest(dest):
                report(folder,b,model)
                continue
            start=time.perf_counter()
            print('starting',b,n,model['maxk'],flush=True)
            totals=np.zeros(3)
            def stream():
                for i,(row,t) in enumerate(pool.imap(sample,((stage,model,j) for j in range(n)),chunksize=1)):
                    assert row['i']==i
                    totals[:]+=t
                    if (i+1)%128==0:
                        print(b,i+1,round(time.perf_counter()-start,2),flush=True)
                    yield row
            emit(dest,stream())
            out=dict(elapsed=time.perf_counter()-start,cpu=totals.tolist(),sha256=digest(dest))
            print(out,flush=True)
            pack(logs,out)
            report(folder,b,model)
if __name__=='__main__':
    for stage in sys.argv[1:]:
        if stage=='freeze':freeze()
        elif stage in ('dev','eval'):run(stage)
        elif stage=='report':
            for b,n in EVAL:
                report(DIR/'eval',b,read(DIR/'predict'/f'{b}.json'))
        else:raise ValueError(stage)
