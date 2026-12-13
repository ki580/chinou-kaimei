"""Frozen rank-law experiments. PYTHONPATH=src;src3;src4 plus libraries."""
from pathlib import Path
import json,sys,time,subprocess
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
from plan import ROOT,DATA,digest,pack,read
import ranks

HERE=Path(__file__).resolve().parent
DB=DATA/'v4'
names=[f'{k}_{s}' for k in ('add','xor')
                    for s in ('odd_full','prime_full','prime_pack','prime_near')]
DEV={k:[(30,60),(77,20),(120,10),(180,4),(310,2)] for k in names}
panel=[(47,5000),(58,5000),(65,5000),(69,5000),(78,5000),(84,5000),
       (92,5000),(102,4500),(116,4000),(138,3000),(174,2500),
       (216,1800),(267,1100),(339,600),(461,330),(612,150),(900,35)]
EVAL={k:panel for k in names}

def folder_for(stage,world,b): return DB/stage/world/str(b)
def spec():
    paths=[HERE/'batch4.py', HERE/'ranks.py', ROOT/'src3/critical.py',ROOT/'requirements.txt',
           *sorted((ROOT/'src').glob('*.py'))]
    old=[DATA/(d+'freeze.json') for d in ('','v2/','v3/')]
    seen={b for p in old for mode in ('dev','eval') for group in read(p)[mode].values() for b,n in group}
    seen.update(b for v in DEV.values() for b,n in v)
    assert all({b,b+1}.isdisjoint(seen) for b,n in panel)
    assert all(p+1<q for (p,_),(q,_) in zip(panel,panel[1:]))
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=4,dev=DEV,eval=EVAL,
      setup='X=2^b. Each group uses a 2x2 crossing of independent x and J, sampled with replacement. '
            'Sample sizes in schedule are groups. Seed as v1, world v4_ plus job name. '
            'x uniformly odd or uniformly prime. full: v random non-parity bits indexed 1..b-1, '
            'pack: ceil(v/2) mandatory low non-parity bits, rest random; near: 1..floor(b/4)-1. '
            'v=round(log2(b*ln(2)/2)), M=2^v. Add or XOR; rank ordered on displacement mask, anchor omitted.',
      forecasts='Note 23. lambda=2M/log X, N Poisson, first quarter/half/three-quarters/all empty. '
            'Primary outcome empty at full size for prime_add and prime_xor, all schemes. '
            'Also mean, factorial moments 2 and 3, split at rank M/2, reciprocal and log(N+1), '
            'squared conditional bias by paired products for given x, J and global. '
            'Brier losses for exp(-lambda), finite Bernoulli 2/log(y) and trial division p<=43 '
            'then finite Bernoulli 1/(V(43)*log(y)). SE across independent groups. '
            'Finite Bernoulli approximations are controls, no fitting. Raw histogram TV descriptive.',
      policy='Local integrity record without trusted timestamp. Forecasts before each label pass. '
             'Any further exploration to be reported as exploratory, not another holdout.',
      sha256={p.relative_to(ROOT).as_posix():digest(p) for p in paths+old})
def check():
    obj=read(DB/'freeze.json')
    if obj['eval']!=json.loads(json.dumps(EVAL)): raise AssertionError('schedule')
    for key,want in obj['sha256'].items():
        if digest(ROOT/key)!=want: raise RuntimeError('precommit mismatch '+key)
def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():
        raise RuntimeError('existing evaluation')
    for name in DEV:
        for b,n in DEV[name]:
            if read(folder_for('dev',name,b)/'score.json')['n_groups']!=n: raise AssertionError
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))
def execute(task):
    stage,name,bs=task
    log=ROOT/'logs'/f'v4_{stage}_{name}_{bs[0]}.txt'
    log.parent.mkdir(exist_ok=True)
    with log.open('w',encoding='utf-8') as f:
        p=subprocess.run([sys.executable,'-u',str(HERE/'batch4.py'),'job',stage,name,*map(str,bs)],
                         stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('see '+str(log))
    print('done',name,bs,flush=True)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='job':
        stage,name=sys.argv[2:4]
        if stage=='eval': check()
        plan=dict((DEV if stage=='dev' else EVAL)[name])
        for b in map(int,sys.argv[4:]):
            folder=folder_for(stage,name,b)
            folder.mkdir(exist_ok=True,parents=True)
            ranks.run(stage,b,plan[b],folder,name)
    elif mode=='freeze': freeze()
    elif mode in ('dev','eval'):
        group=DEV if mode=='dev' else EVAL
        jobs=[(mode,name,[b for b,n in items]) for name,items in group.items()]
        with ThreadPoolExecutor(max_workers=int(sys.argv[2]) if len(sys.argv)>2 else 5) as pool:
            list(pool.map(execute,jobs))
    else: raise ValueError(mode)
