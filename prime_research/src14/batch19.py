"""python src14/batch19.py dev | freeze | eval | report
Use the lab site & src on PYTHONPATH. Do not run python -O.
"""
from pathlib import Path
from time import perf_counter
import json,sys,platform,statistics as st,os,gc,hashlib
from math import gcd,prod
from plan import randgen,ROOT,DATA,pack,read,digest
from rank19 import Rank
from rough19 import rough,extract_primes,primes
import baselines19 as ref
import flint,gmpy2
assert __debug__
try: import psutil
except ImportError: psutil=None
DEV=dict(Ls=[20,24],clusters=4,ncase=1,rough=[(23,16,13,128),(27,17,17,512)])
EVAL=dict(Ls=[25,27,29,30,32,34,36],clusters=8,ncase=2,
          rough=[(28,17,17,256),(31,17,19,512),(33,18,23,1024),
                 (35,18,13,2048),(36,19,17,384),(38,20,19,768),(39,21,23,1536)])
EVAL=json.loads(json.dumps(EVAL))
DEV=json.loads(json.dumps(DEV))
DIR=DATA/'v19'
FILES=['src14/'+f for f in ['rank19.py','rough19.py','boundary19.cpp','baselines19.py','build_baseline.ps1','batch19.py']]+['src/plan.py']
def freeze():
    return dict(dev=DEV,eval=EVAL,source={f:digest(ROOT/f) for f in FILES},
                seed='phase-study-2026-v1/19/{world}/{stage}/{L}/{0}',
                verify='exact pi at new random cutoffs and during nth, exact nth, exact rough and interval prime list, both grid transfers and all corrections individually verified',
                scope='finite variants of 1687-1690, 1696, 1698-1700, not an implementation of the asymptotic bounds')
def timed(fn,*args):
    t=perf_counter();r=fn(*args);return r,perf_counter()-t
def baseline(fn,*args):
    # Report median of five single calls including conversion to Python lists.
    times=[]
    for _ in range(5):
        r,dt=timed(fn,*args);times.append(dt)
    return r,st.median(times)
def hashed(a):
    return hashlib.sha256(b''.join(x.to_bytes(8,'little') for x in a)).hexdigest()
def mem():
    if psutil:
        r=psutil.Process().memory_info()
        return getattr(r,'peak_wset',r.rss)
def rank_task(stage,L,plan):
    X=1<<L
    rng=randgen(stage,'19/positions',L)
    queries=[rng.randrange(X//8,X+1) for _ in range(plan['clusters'])]
    indexes=[rng.randrange(2*X//(5*L),6*X//(5*L)) for _ in range(plan['ncase'])]
    r,setup=timed(Rank,L)
    D=dict(L=L,P=r.P,m=r.M,H=r.H,setup=setup,position=[],nth=[])
    for y in queries:
        x,dt=timed(r.rank,y);D['position'].append(dict(y=y,pi=x,dt=dt))
    for n in indexes:
        before=len(r.calls)
        z,dt=timed(r.nth,n);D['nth'].append(dict(n=n,p=z,dt=dt,calls=len(r.calls)-before))
    D['process_peak_bytes_so_far']=mem()
    D['calls']=r.calls
    for row in D['position']:
        x,dt=baseline(ref.pi,row['y'])
        assert x==row['pi']
        row['pc91']=dt
    for row in D['nth']:
        x,dt=baseline(ref.nth,row['n'])
        assert x==row['p']
        row['pc91']=dt
    for w in D['calls']:
        assert ref.pi(w['y'])==w['pi']
    return D
def rough_task(stage,L,J,R,H):
    start=randgen(stage,'19/rough',L).randrange(1<<(L-1),(1<<L)-(1<<J))
    N=1<<J
    (a,s),dt=timed(rough,start,N,R,H)
    z,t=timed(extract_primes,start,N,R,a)
    D=dict(L=L,start=start,N=N,R=R,H=H,rough=s,rough_time=dt,
           post_time=t,primes=len(z),prime_hash=hashed(z),rough_hash=hashed(a),
           process_peak_bytes_so_far=mem())
    # Independent check for every position.
    truth,dt=baseline(ref.interval,start,start+N-1)
    assert z==truth
    D['primesieve']=dt
    P=prod(primes(R))
    assert a==[x for x in range(start,start+N) if gcd(x,P)==1]
    return D
def run(stage):
    plan=DEV if stage=='dev' else EVAL
    if stage=='eval':assert freeze()==read(DIR/'freeze.json')
    path=DIR/stage
    pack(path/'platform.json',dict(python=sys.version,system=platform.platform(),flint=flint.__version__,
         gmp=gmpy2.version(),primecount='9.1',primesieve='12.18',threads=1))
    for args in plan['rough']:
        z=rough_task(stage,*args)
        pack(path/f"rough{args[0]}.json",z)
        print('rough',args,z['primes'],z['rough_time'],flush=True)
        gc.collect()
    for L in plan['Ls']:
        z=rank_task(stage,L,plan)
        pack(path/f"position{L}.json",z)
        print('rank',L,z['setup'],z['nth'][0]['dt'],z['nth'][0]['p'],flush=True)
        gc.collect()
def report(stage):
    s=DEV if stage=='dev' else EVAL
    pos=[read(DIR/stage/f'position{L}.json') for L in s['Ls']]
    roughs=[read(DIR/stage/f'rough{a[0]}.json') for a in s['rough']]
    z=[r for d in pos for r in d['position']]
    n=[r for d in pos for r in d['nth']]
    c=[r for d in pos for r in d['calls']]
    print('fixed, nth, calls, unique, all transfers',len(z),len(n),len(c),len(set(w['y'] for w in c)),2*len(c))
    print('L setup rank PC after nth PCnth process-peak')
    for d in pos:
        print(d['L'],d['setup'],*[st.median(r[key] for r in d[mode]) for mode in ['position','nth'] for key in ['dt','pc91']],d['process_peak_bytes_so_far'])
    print('correction totals',list(map(sum,zip(*(r['correction'] for r in c)))))
    print('fixed coarse wrong',sum(r['coarse']!=r['pi'] for d in pos for r in d['calls'][:s['clusters']]))
    print('last one',pos[-1]['nth'][-1],pos[-1]['calls'][1])
    print('windows, lengths, primes, rough time, rest, primesieve',len(roughs),*[sum(r[col] for r in roughs) for col in ['N','primes','rough_time','post_time','primesieve']])
    for col in ('blocks','initial','overfull','decoded','total'):
        print(col,sum(r['rough'][col] for r in roughs))
if __name__=='__main__':
    action=sys.argv[1]
    if action=='freeze':
        p=DIR/'freeze.json'
        if p.exists():assert read(p)==freeze()
        else:pack(p,freeze())
    elif action=='report':report(sys.argv[2] if len(sys.argv)>2 else 'eval')
    elif action in ('dev','eval'):run(action);report(action)
    else:raise ValueError
