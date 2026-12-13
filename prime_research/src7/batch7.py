"""Four disjoint stages: dev, freeze, predict, evaluate. Evaluation is resumable per cohort."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys, time, bisect, gc
from datetime import datetime,timezone
from multiprocessing import get_context
from plan import DATA,ROOT,pack,read,emit,load_rows,digest
import returns as rt
from evaluate7 import score

DB=DATA/'v7'
DEV=[[67,1,128],[67,3,96],[67,5,80],[87,6,24],[87,7,8],[173,4,12]]
EVAL=[[97,1,8192],[97,3,8192],[97,5,8192],[97,6,8192],[97,7,2048],[183,2,8192],[183,4,4096]]
def path(stage,b,k,model):
    return DB/stage/f'{b}_{k}_{model}'
def spec():
    old=[DATA/(d+'freeze.json') for d in ('','v2/','v3/','v4/','v5/','v6/')]
    seen={g[0] for p in old[:4]+old[5:] for mode in ('dev','eval') for group in read(p)[mode].values() for g in group}
    seen.update(b for mode in ('dev','eval') for b,h,n in read(old[4])[mode])
    assert all(min(abs(b+1-i) for i in seen)>1 for b,k,n in EVAL)
    paths=[*old,ROOT/'requirements.txt',ROOT/'requirements-v5.txt',
           ROOT/'src/plan.py',ROOT/'src/core.py',*sorted((ROOT/'src7').glob('*.py')),
           ROOT/'src7/wheel7.cpp',ROOT/'tests/test_v7.py']
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=7,dev=DEV,eval=EVAL,
        models=['A','P'],cutoffs=rt.CUTS,verification_z=rt.CERT,
        sampling='[b,k,n] PER model. X=2^b, k distinct points sampled uniformly on [2X,3X). '
         'A conditions on admissibility, P on all points prime. Neither uses positive shifts to select the pattern. '
         'k=1 is an extra control outside the asymptotic theorem. Verify no queried labels on positive shifts '
         'during sampling and all evaluation intervals disjoint. Seed from plan.randgen.',
        targets='All positive t to max(floor(4H),D) with every h_i+t prime. H = product(log h_i) / '
         'singular series cut at 4093. Count N in (0,H],(H,2H],(2H,3H],(3H,4H]. '
         'Check CDF of first time T/H on [0,4], its max discrepancy there, first 95% and 50% quantiles, '
         'joint mean and covariance of N, distribution of total. Theorem predicts limits, no finite error. '
         'For each independent cohort D=nearest integer to geometric mean of H before labels. '
         'Primary comparison b=97 k=6 separately in both ensembles. Compute squared error for event T<=D, '
         'probability 1-exp(-D/H), compare to best single constant fitted even on labels (deliberately favorable '
         'to the control), mean predicted probability, model using (log X)^k instead of product, '
         'and all indicated cutoffs. Paired standard errors descriptive only. Also report ensembles, scale, '
         'and results at all k. The local formula is a Hardy-Littlewood heuristic; no speedup claim.',
        policy='Development data does not use evaluation bands. Locally hashed, not externally timestamped. '
         'No decisions on evaluation ranges after freeze. Verification outputs and timings kept separately.',
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in paths})
def check():
    doc=read(DB/'freeze.json')
    assert doc['eval']==EVAL
    for key,sha in doc['sha256'].items():
        if digest(ROOT/key)!=sha:raise RuntimeError('changed '+key)
def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():raise RuntimeError('existing experiment')
    for b,k,n in DEV:
        for model in ('A','P'): assert read(path('dev',b,k,model)/'score.json')['n']==n
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))
def predict(stage,groups):
    if stage=='eval': check()
    log=DB/stage/'predictions.json'
    if log.exists(): raise RuntimeError('predictions already frozen')
    files={}
    audit={}
    for b0 in sorted(set(x[0] for x in groups)):
        spans=[]
        screen=[]
        for b,k,n in groups:
            if b!=b0: continue
            for model in ('A','P'):
                f=path(stage,b,k,model)
                if (f/'labels.gz').exists(): raise RuntimeError('labels exist')
                start=time.perf_counter()
                rows=rt.cohort(stage,b,k,n,model,screen)
                assert max(r['end'] for r in rows)<1<<b
                spans.extend((x+1,x+r['end']) for r in rows for x in r['h'])
                perf=dict(draw_s=sum(r.pop('draw_ns') for r in rows)*1.e-9,
                          forecast_s=sum(r.pop('forecast_ns') for r in rows)*1.e-9)
                emit(f/'predictions.gz',rows)
                pack(f/'predict.json',dict(**perf,wall_s=time.perf_counter()-start))
                files[f.name]=digest(f/'predictions.gz')
                print(f.name,files[f.name],round(time.perf_counter()-start,3),flush=True)
        spans.sort()
        screen.sort()
        pairs=sum(u[1]>=v[0] for u,v in zip(spans,spans[1:]))
        collided=sum(bisect.bisect_right(screen,v)-bisect.bisect_left(screen,u) for u,v in spans)
        audit[str(b0)]=dict(spans=len(spans),sampling_queries=len(screen),
                            overlap=pairs,screen_in_window=collided)
        if pairs or collided:raise RuntimeError('overlapping windows '+str(audit))
        del spans, screen
        gc.collect()
    pack(log,dict(utc=datetime.now(timezone.utc).isoformat(),sha256=files,audit=audit))
    print('PREDICTION SHA256',digest(log),flush=True)
def evaluate(stage,groups,workers,choose=None):
    if stage=='eval':check()
    log=DB/stage/'predictions.json'
    files=read(log)['sha256']
    for name,v in files.items():
        if digest(DB/stage/name/'predictions.gz')!=v:raise RuntimeError('forecast drift')
    with get_context('spawn').Pool(workers) as pool:
        for b,k,n in groups:
            for model in ('A','P'):
                f=path(stage,b,k,model)
                if choose and f.name not in choose:continue
                assert f.name in files
                if (f/'score.json').exists():continue
                start=time.perf_counter()
                rows=list(load_rows(f/'predictions.gz'))
                assert len(rows)==n
                if not (f/'labels.gz').exists():
                    results=pool.map(rt.check_row,rows,chunksize=max(1,min(8,n//(workers*4))))
                    emit(f/'incomplete.gz',results)
                    (f/'incomplete.gz').rename(f/'labels.gz')
                    pack(f/'timing.json',dict(workers=workers,wall_s=time.perf_counter()-start))
                labels=list(load_rows(f/'labels.gz'))
                report=score(rows,labels)
                pack(f/'score.json',dict(**report,check_digest=digest(f/'labels.gz'),
                     plan_digest=digest(log),pred_digest=files[f.name]))
                print(f.name,round(report['Brier']['fit_event']['delta'],5),
                      round(report['ks4'],5),report['count4'],round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    workers=int(os.getenv('V7_WORKERS','6'))
    mode=sys.argv[1]
    if mode=='freeze': freeze()
    elif mode=='dev':
        if not (DB/'dev/predictions.json').exists():predict('dev',DEV)
        evaluate('dev',DEV,workers)
    elif mode=='predict':predict('eval',EVAL)
    elif mode=='evaluate':evaluate('eval',EVAL,workers,sys.argv[2:])
    else:raise ValueError(mode)
