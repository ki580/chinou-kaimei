"""Prime progression experiment. Each public law is saved before any target x is drawn."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys,time
from multiprocessing import get_context
from datetime import datetime,timezone
from plan import DATA,ROOT,pack,read,emit,load_rows,digest,randgen
import clocks as cl
import verify8 as v
import scores8

DB=DATA/'v8'
DEV=dict(bits=68,n=128,nlong=32,repeat=1,mc=1024)
EVAL=dict(bits=235,n=4096,nlong=256,repeat=3,mc=65536)
GROUPS=[['none',1,[],1],['start',1,[0],1],['twin',1,[0,2],1],['residue',1,[0],30],
        ['smooth',210,[0],1],['ordinary',0,[0],1],['ordinary_twin',0,[0,2],1]]
def schedule(spec):
    for rep in range(spec['repeat']):
        for j,(name,factor,R,m) in enumerate(GROUPS):
            yield f'{rep}_{name}',rep,rep*len(GROUPS)+j,factor,R,m
def spec():
    old=[DATA/(d+'freeze.json') for d in ('','v2/','v3/','v4/','v5/','v6/','v7/')]
    seen={g[0] for p in old[:4]+[old[5]] for mode in ('dev','eval') for group in read(p)[mode].values() for g in group}
    seen.update(g[0] for p in [old[4],old[6]] for mode in ('dev','eval') for g in read(p)[mode])
    assert all(i<=226 or i>=255 for i in seen)
    paths=[*old,ROOT/'requirements.txt',ROOT/'requirements-v5.txt',ROOT/'src/plan.py',
           ROOT/'src/core.py',*sorted((ROOT/'src8').glob('*.py')),ROOT/'tests/test_v8.py']
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=8,dev=DEV,eval=EVAL,
        groups=GROUPS,z=cl.Z,series_cutoff=cl.MAX_P,wheel_cutoff=v.PRE,screen_cutoff=v.CUT,
        sampling='n per group per repetition. Q=2^bits. q=1 for factor=0, else factor times uniform prime '
          'with q in [Q,Q+Q/2^23), drawn per repetition (same q within a factor). Separate disjoint '
          'stripes [Q/2+gQ/64, Q/2+gQ/64+Q/128). x uniform in stripe, gcd(x,q)=1, x+hq prime at h in R. '
          'x mod 30 fixed at 1,7,11 respectively only in residue, otherwise no such conditioning. '
          'Hidden x drawn after freezing all forecasts. No label used twice. PCG64 for phases '
          'seeded separately, MT19937 hashed strings for x and q. Reject composites via GMP, '
          'confirm positives via fmpz.is_prime. No base prime list beyond the small sieve in forecasts.',
        targets='First prime x+(s+t)q for t=1,...,ceil(8mu) or censored. s=max(R or [0]), '
          'mu=phi(q)/q log Q, sigma=mu prod_{p|m,p does not divide q}(1-1/p). '
          'Count to ceil(8mu), first nlong rows also to ceil(64mu). Exact enumeration.',
        metrics='Primary group start. Pool 3 repetitions equally. Top round(.1 sigma) success of clock and '
          'local against earliest possible times feasible. Also top 1, 5, round(sigma), round(2sigma), '
          'nats, Brier, CDF, count mean and variance, other groups, paired SEs descriptive. '
          'Probability models from public parameters only. Ordinary groups have q=1 outside theorem, '
          'none is a control with no forced prime. Large-q theorems cover almost all q asymptotically, '
          'do not certify specific q. No running time superiority claimed.',
        policy='Local hashes only. No public timestamp. Save results separately and resume per population.',
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in paths})
def check():
    doc=read(DB/'freeze.json')
    assert doc['eval']==EVAL and doc['groups']==GROUPS
    for key,sha in doc['sha256'].items():
        if digest(ROOT/key)!=sha:raise RuntimeError('changed '+key)
def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():raise RuntimeError('existing experiment')
    for name,*_ in schedule(DEV):
        assert read(DB/'dev'/name/'score.json')['n']==DEV['n']
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))
def public(stage,params,rep,g,factor,R,m):
    bits=params['bits']
    Q=1<<bits
    lo=Q//2+g*(Q//64)
    q,factors=v.modulus(stage,bits,rep,factor)
    b=[1,7,11][rep] if m==30 else 0
    return cl.public(q,factors,R,m,b,lo,lo+Q//128,bits)
def stripes(u):
    lo,hi,q=u['lo'],u['hi']-1,u['q']
    last=u['s']+u['last']
    if q==1:return [(lo,hi+last)]
    return [(lo+h*q,hi+h*q) for h in range(last+1)]
def predict(stage,params):
    if stage=='eval':check()
    log=DB/stage/'predictions.json'
    if log.exists():raise RuntimeError('predictions already frozen')
    files={}
    spans=[]
    for name,rep,g,factor,R,m in schedule(params):
        f=log.parent/name
        if (f/'labels.gz').exists() or (f/'samples.gz').exists():raise RuntimeError('observations exist')
        start=time.perf_counter()
        u=public(stage,params,rep,g,factor,R,m)
        spans.extend(stripes(u))
        mod_s=time.perf_counter()-start
        seed=randgen(stage,'clock8-mc',u['bits'],g).getrandbits(128)
        obj=cl.forecast(u,seed,params['mc'])
        predict_s=time.perf_counter()-start-mod_s
        pack(f/'prediction.json',obj)
        files[name]=digest(f/'prediction.json')
        pack(f/'predict.json',dict(modulus_s=mod_s,forecast_s=predict_s))
        print(name,files[name],round(predict_s,2),flush=True)
    spans.sort()
    assert all(a[1]<b[0] for a,b in zip(spans,spans[1:]))
    if stage=='eval':assert 2**234<=spans[0][0] and spans[-1][1]<2**249
    pack(log,dict(utc=datetime.now(timezone.utc).isoformat(),sha256=files,
                  stripes=len(spans),low=spans[0][0],high=spans[-1][1]))
    print('PREDICTION SHA256',digest(log),flush=True)
def evaluate(stage,params,workers,choose=None):
    if stage=='eval':check()
    log=DB/stage/'predictions.json'
    files=read(log)['sha256']
    for name,sha in files.items():
        if digest(log.parent/name/'prediction.json')!=sha:raise RuntimeError('changed '+name)
    with get_context('spawn').Pool(workers) as pool:
        for name,*_ in schedule(params):
            f=log.parent/name
            if choose and name not in choose: continue
            if (f/'score.json').exists():continue
            start=time.perf_counter()
            pred=read(f/'prediction.json')
            assert name in files
            u=pred['public']
            n=params['n']
            if not (f/'samples.gz').exists():
                args=[(stage,u,name+'-'+str(i),min(64,n-i)) for i in range(0,n,64)]
                samples=pool.map(v.sample_chunk,args,chunksize=1)
                emit(f/'incomplete.gz',samples)
                (f/'incomplete.gz').rename(f/'samples.gz')
                pack(f/'draw.json',dict(workers=workers,wall_s=time.perf_counter()-start))
            samples=list(load_rows(f/'samples.gz'))
            audit=v.audit(stage,u,samples)
            assert audit['n']==n
            xs=[x for ch in samples for x in ch['rows']]
            args=[(x,u['q'],u['s'],u['last' if i<params['nlong'] else 'end']) for i,x in enumerate(xs)]
            if not (f/'labels.gz').exists():
                step=time.perf_counter()
                labels=pool.map(v.check,args,chunksize=4)
                emit(f/'incomplete.gz',labels)
                (f/'incomplete.gz').rename(f/'labels.gz')
                pack(f/'timing.json',dict(workers=workers,wall_s=time.perf_counter()-step))
            labels=list(load_rows(f/'labels.gz'))
            assert len(labels)==n
            assert all((a[0],a[3])==(r['x'],r['n']) for a,r in zip(args,labels))
            rep=scores8.score(pred,labels)
            pack(f/'score.json',dict(**rep,audit=audit,check_digest=digest(f/'labels.gz'),
                 sample_digest=digest(f/'samples.gz'),plan_digest=digest(log),pred_digest=files[name]))
            k='top'+str(rep['k10'])
            print(name,k,[round(rep['models'][a][k]['mean'],5) for a in ('feasible','local','clock')],
                  'N',round(rep['count']['observed']['mean'],2),round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    workers=int(os.getenv('V8_WORKERS','6'))
    mode=sys.argv[1]
    if mode=='freeze':freeze()
    elif mode=='dev':
        if not (DB/'dev/predictions.json').exists():predict('dev',DEV)
        evaluate('dev',DEV,workers)
    elif mode=='predict':predict('eval',EVAL)
    elif mode=='evaluate':evaluate('eval',EVAL,workers,sys.argv[2:])
    else:raise ValueError(mode)
