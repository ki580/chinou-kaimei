"""Dev then freeze then out-of-sample measurements for 10, 12, 13.
Run from prime_research/ with both src/ and src2/ on PYTHONPATH.
"""
import json,sys,time,subprocess
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from plan import ROOT,DATA,digest,pack,read
import oracle2,memory2,budget2

HERE=Path(__file__).resolve().parent
DB=DATA/'v2'
JOBS={'oracle_int':oracle2,'oracle_prime':oracle2,'memory':memory2,'budget':budget2}
DEV_ORACLE=[(17,150),(40,150),(67,80),(83,12)]
EVAL_ORACLE=[(22,12000),(29,12000),(37,12000),(46,10000),(55,8000),(63,6000),
             (71,2500),(81,1000),(91,400),(107,160),(121,60)]
DEV=dict(oracle_int=DEV_ORACLE,oracle_prime=DEV_ORACLE,
         memory=[(13,None),(17,None),(21,None)],
         budget=[(17,2000),(45,2000),(73,800),(120,200),(310,60)])
EVAL=dict(oracle_int=EVAL_ORACLE,oracle_prime=EVAL_ORACLE,
          memory=[(15,None),(20,None),(24,None),(27,None),(28,None)],
          budget=[(25,80000),(38,80000),(50,80000),(61,80000),(77,60000),
                  (100,50000),(162,40000),(223,35000),(342,20000),(513,15000),
                  (739,9000),(997,6000),(1215,3000)])
# Experiments are separate. Reserve blocks for each policy from development sets.
assert {b for w in DEV for b,n in DEV[w]}.isdisjoint({b for w in EVAL for b,n in EVAL[w]})

def folder_for(stage,world,b):
    return DB/stage/world/str(b)

def spec():
    files=[HERE/(name+'.py') for name in ('batch2','oracle2','memory2','budget2')]
    files+=sorted((ROOT/'src').glob('*.py'))+[ROOT/'requirements.txt',DATA/'freeze.json']
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=2,dev=DEV,eval=EVAL,
        data='X=2^b; integers or primes in [X,2X) sampled with replacement. '
             'Seed as v1, world v2_ plus job name. V2 memory exhaustive, not random.',
        forecasts={
            'budget':'Lists of k=1,2,3 earliest survivors of the affordable primorial '
              'or cutoff, and low bits (odd) and fixed control. Main score is unconditional first-hit. '
              'Check k*exp(gamma)*log(u)/L; compare finite independence using the integrated rate. '
              'Only labels up to the largest forecast displacement are needed.',
            'oracle':'Measure number of probes and success, including caps at 10L. '
              'Uncharged v=floor(L/ell) wheel for full, square, hybrid, bit. '
              'Full past LPF vs bound L^2, forward hybrid vs bit. Cold and learn have no initial '
              'knowledge, skipping known multiples up to w and v. '
              'Forecast orders K (or K2) for past, B for bits at a prime origin. '
              'Predictions certified only on CRT recovery or forward prime.',
            'memory':'Exact Shannon conditional entropy and best single answer with a complete table, '
              'locations unique, locations with certain next, each k<=24 until all unique. '
              'Also fit suffix-mode rules only on [X,1.5X) and score on [1.5X,2X) with a guard '
              'of 25 primes. Suffix fallback uses support >=1 or >=8. '
              'The empirical ceilings use all answers and are descriptive only.'},
        policy='Preregistered local hashes, no trusted timestamp. Coverage and certainty are separate. '
               'No coefficients refit on held-out examples. Further analyses labelled exploratory.',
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
            size=read(folder_for('dev',name,b)/'score.json')['n']
            if n is not None and size!=n: raise AssertionError
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))

def worker(job):
    stage,world,b,n=job
    folder=folder_for(stage,world,b)
    folder.mkdir(exist_ok=True,parents=True)
    if stage=='eval': check()
    JOBS[world].run(stage,b,n,folder,world)

def execute(task):
    stage,name,bs=task
    path=ROOT/'logs'/f'v2_{stage}_{name}_{bs[0]}.txt'
    path.parent.mkdir(exist_ok=True)
    with path.open('w',encoding='utf-8') as f:
        p=subprocess.run([sys.executable,'-u',str(HERE/'batch2.py'),'job',stage,name,*map(str,bs)],
                         stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('see '+str(path))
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
            if name=='budget' and mode=='eval':
                tasks.extend((mode,name,bs[i::3]) for i in range(3))
            else: tasks.append((mode,name,bs))
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(execute,tasks))
        print('complete',mode,round(time.perf_counter()-t,2))
    else: raise ValueError
