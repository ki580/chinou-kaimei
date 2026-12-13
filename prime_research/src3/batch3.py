"""Critical-window probes for notes 14, 16 and 18. Use PYTHONPATH=src;src3."""
from pathlib import Path
import json,sys,time,subprocess
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
from plan import ROOT,DATA,digest,pack,read
import critical

HERE=Path(__file__).resolve().parent
DB=DATA/'v3'
pilot=[(30,60),(52,30),(87,20),(132,6),(226,2)]
DEV=dict(block0=pilot,scatter0=pilot,block1=pilot,block2=pilot,block3=pilot[:3])
panel=[(32,8000),(42,8000),(49,8000),(57,8000),(64,8000),(75,8000),
       (89,5000),(106,3000),(131,1800),(152,1200),(201,800),(272,400),(386,230),
       (524,120),(812,45)]
EVAL=dict(block0=panel,scatter0=panel,block1=panel,
          block2=[(32,3000),(42,2400),(49,2000),(57,1800),(64,1600),(75,1200),
                  (89,1000),(106,700),(131,500),(152,350),(201,180)],
          block3=[(32,1200),(42,800),(49,500),(57,300),(64,200),(75,100),(89,50)])

def folder_for(stage,world,b):
    return DB/stage/world/str(b)

def spec():
    files=[HERE/(name+'.py') for name in ('batch3','critical')]
    files+=sorted((ROOT/'src').glob('*.py'))+[ROOT/'requirements.txt',DATA/'freeze.json',DATA/'v2/freeze.json']
    old=[read(DATA/f) for f in ['freeze.json','v2/freeze.json']]
    seen={b for spec in old for group in ('dev','eval') for w,items in spec[group].items() for b,n in items}
    seen.update(b for w in DEV for b,n in DEV[w])
    assert seen.isdisjoint({b for w in EVAL for b,n in EVAL[w]})
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=3,dev=DEV,eval=EVAL,
        data='X=2^b; primes in [X,2X) sampled with replacement. Seed as v1, '
             'world v3_ plus job name. Final digit 0..3 is given past gap count a. '
             'Input masks the w moving bits plus trivial parity, low block or random subset.',
        forecasts={
            'primary':'v=round((a+1)log2(log X)), j=3 split bits. Also record j=0..5. '
               'ID=ordinary prime origin, g=first gap. Compare fixed leading bits against adaptively '
               'chosen most balanced bits in parent, and parent ceiling min(1,2^j/N). '
               'Count actual top-1 hits, and exact conditional accuracies and H given each parent.',
            'law':'For block: rate c=2^v/log(parent center)^(a+1) times exp(-past span/log(center)) '
               'times truncated singular series p<=4096. Fixed leaf excess N-1 in true leaf modeled '
               'as Poisson(rate). Compute unique, mean ID, parent cap, limiting adaptive, '
               'excess negative log-likelihood, unique Brier, inverse-count MSE. '
               'Compare with rate c and span-only. For scatter0 same marginal heuristic is exploratory. '
               'Only adaptive envelope min(1,1/c) for a=0 with diverging parent factor is proved '
               'unconditionally, and equivalence of asymptotic ID and g in the critical range.'},
        policy='Local hashes, no trusted timestamp. Fixed rules; no coefficient fitting on evaluation. '
               'Complete decision trees (including all predicted g) computed before actual label scans. '
               'Standard errors over independent sampled parents; j within one panel paired. '
               'Further analyses exploratory.',
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files})

def check():
    obj=read(DB/'freeze.json')
    if obj['eval']!=json.loads(json.dumps(EVAL)): raise AssertionError('schedule')
    for key,want in obj['sha256'].items():
        if digest(ROOT/key)!=want: raise RuntimeError('precommit mismatch '+key)

def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():
        raise RuntimeError('existing evaluation record')
    for name in DEV:
        for b,n in DEV[name]:
            if read(folder_for('dev',name,b)/'score.json')['n']!=n: raise AssertionError
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))

def worker(job):
    stage,world,b,n=job
    folder=folder_for(stage,world,b)
    folder.mkdir(exist_ok=True,parents=True)
    if stage=='eval': check()
    critical.run(stage,b,n,folder,world)

def execute(task):
    stage,name,bs=task
    log=ROOT/'logs'/f'v3_{stage}_{name}_{bs[0]}.txt'
    log.parent.mkdir(exist_ok=True)
    with log.open('w',encoding='utf-8') as f:
        p=subprocess.run([sys.executable,'-u',str(HERE/'batch3.py'),'job',stage,name,*map(str,bs)],
                         stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('see '+str(log))
    print('done',name,bs,flush=True)

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='job':
        stage,name,*bs=sys.argv[2:]
        for b in map(int,bs):
            worker((stage,name,b,dict((DEV if stage=='dev' else EVAL)[name])[b]))
    elif mode=='freeze': freeze()
    elif mode in ('dev','eval'):
        t=time.perf_counter()
        if mode=='eval': check()
        tasks=[]
        for name,items in (DEV if mode=='dev' else EVAL).items():
            if len(sys.argv)>2 and name not in sys.argv[2:]: continue
            bs=[b for b,n in items]
            tasks.append((mode,name,bs))
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(execute,tasks))
        print('complete',mode,round(time.perf_counter()-t,2))
    else: raise ValueError
