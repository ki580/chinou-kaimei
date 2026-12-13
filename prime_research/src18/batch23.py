"""V23 positive-only minimum certificates for hidden origin and units."""
import os
for env in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[env]='1'
import sys,platform
import numpy as np
import gmpy2,flint
from multiprocessing import get_context
from time import perf_counter,process_time
from plan import DATA,ROOT,read,digest,pack,emit,load_rows
from experiment import trial
from slots import schedule,moduli

DIR=DATA/'v23'
EVAL=[[55,2,10,160],[58,3,10,144],[72,4,16,112],[84,2,19,112],[98,3,22,88],[117,2,26,64],
      [132,4,30,48],[155,2,36,32],[160,3,41,32]]
DEV=[[53,2,7,4],[59,3,10,4],[61,4,12,4],[82,2,14,4],[99,3,22,4],[130,4,22,4]]
FILES=['src/plan.py','src/core.py']+['src18/'+name+'.py' for name in ('slots','geometry','meter','experiment','batch23')]
def plan():
    return dict(dev=DEV,eval=EVAL,files={f:digest(ROOT/f) for f in FILES},
      versions=dict(python=platform.python_version(),flint=flint.__version__,gmpy=gmpy2.version(),numpy=np.__version__),
      schedules={str(b):list(schedule(b,d,5,k)) for b,d,k,n in EVAL},
      hypothesis='Exact d(P-1) positives without restart. Report timeouts, invalid readings, extra merging due to zeros. d=2 compare to first full certificate under passive sampling with solved small planes removed. 1/4 of slopes sampled random, other 3/4 deterministic edge cases. x uniform integer; also predict next natural prime.',
      seed='phase-study-2026-v1/23/{input,active,passive}/{stage}/{b}/{k}/{d}/{index}')
def report(stage,b,d,k,n):
    dest=DIR/stage/f'{b}.jsonl.gz'
    rows=list(load_rows(dest))
    assert len(rows)==n
    assert len({r['x'] for r in rows})==n
    P=moduli(b)[-1]
    ok=[r for r in rows if 'answer' in r]
    bad=[(r['i'],r['error']) for r in rows if 'error' in r]
    valid=all(len(r['points'])==d*(P-1) and r['answer']==[r['x'],r['a']] for r in ok)
    z=lambda v:dict(mean=float(np.mean(v)),median=float(np.median(v)),min=int(min(v)),max=int(max(v)),sd=float(np.std(v)))
    out=dict(b=b,d=d,k=k,n=n,P=P,m=d*(P-1),ok=len(ok),bad=bad,valid=valid,slots=schedule(b,d,5,k)[1],
             calls=z([r['calls'] for r in rows]),zero=sum(bool(r['zero']) for r in ok),
             topzero=sum(P in r['zero'] for r in ok),throws=z([r.get('throws',0) for r in rows]))
    if ok:
        out['future']=z([r['prediction'] for r in ok])
        out['wait']=max(max(r['waits']) for r in ok)
    if d==2:
        out['passive']=dict(failed=sum(bool(r['passive']['missing']) for r in rows),
        n=z([r['passive']['n'] for r in rows]),calls=z([r['passive']['calls'] for r in rows]),
        more=sum(r['passive']['calls']>r['calls'] for r in rows))
    print(stage,b,d,len(ok),valid,out['zero'],out['topzero'],round(out['calls']['mean'],1),out.get('passive',''),flush=True)
    pack(DIR/stage/f'summary{b}.json',out)
def run(stage):
    if stage=='eval':assert plan()==read(DIR/'freeze.json')
    with get_context('spawn').Pool(int(os.environ.get('WORKERS23','3'))) as pool:
        for b,d,k,n in EVAL if stage=='eval' else DEV:
            dest=DIR/stage/f'{b}.jsonl.gz'
            timing=DIR/stage/f'time{b}.json'
            if timing.exists() and read(timing)['sha256']==digest(dest):
                report(stage,b,d,k,n)
                continue
            t=perf_counter()
            trials=pool.map(trial,[(stage,b,k,d,i,5,True) for i in range(n)],chunksize=2)
            elapsed=perf_counter()-t
            emit(dest,(r for r,tt in trials))
            pack(timing,dict(sha256=digest(dest),seconds=elapsed,active_cpu=sum(tt[0] for r,tt in trials),
                              passive_cpu=sum(tt[1] for r,tt in trials)))
            report(stage,b,d,k,n)
if __name__=='__main__':
    for cmd in sys.argv[1:]:
        if cmd=='freeze':
            pack(DIR/'freeze.json',plan())
        elif cmd in ('eval','dev'):run(cmd)
        elif cmd=='report':
            for row in EVAL:report('eval',*row)
