"""Chapter 380. Dense arithmetic experiments with no timing extrapolation."""
import sys,time,platform,hashlib
from plan import pack,read,digest,DATA,ROOT,randgen
from rank20 import Rank20,q
assert __debug__
base=DATA/'v20'
files=['src/plan.py','src/core.py','src14/boundary19.cpp','src14/rank19.py',
       'src14/baselines19.py','src15/rank20.py','src15/batch20.py']
spec=dict(dev=[20,24],eval=[21,23,26,28,31,33,35],rank_queries=6,nth_queries=2,seed='20/position')
def manifest():
    return dict(design=spec,source={f:digest(ROOT/f) for f in files})

def batch(stage,L):
    start=time.perf_counter()
    rng=randgen(stage,spec['seed'],L)
    X=1<<L
    ys=rng.sample(range(X//8,X+1),spec['rank_queries'])
    ns=rng.sample(range(2*X//(5*L),6*X//(5*L)+1),spec['nth_queries'])
    a=Rank20(L)
    setup=time.perf_counter()-start
    pos=[a.rank(y) for y in ys]
    nths=[a.nth(n) for n in ns]
    elapsed=time.perf_counter()-start
    failures=a.counter()
    import baselines19 as pc
    for r in a.calls:
        correct=pc.pi(r['y'])
        assert r['pi']==correct,(L,r,correct)
    for n,p in zip(ns,nths):
        assert pc.nth(n)==p and pc.pi(p-1)==n-1 and pc.pi(p)==n
    unique={v['y'] for v in a.calls}
    fail_unique={v['y'] for v in a.calls if v['omit_E_squared_mod_q']}
    body=dict(L=L,stage=stage,q=q,cuts=a.cuts,M=a.M,H=a.H,
              prime_count_input=len(a.pr),ds=len(a.ds),max_main=a.max_step,
              bands=a.bands,T_terms=a.component_counts,
              positions=list(zip(ys,pos)),nth=list(zip(ns,nths)),
              rank_checks=len(a.calls),rank_unique=len(unique),omit_E2=failures,
              omit_E2_unique=len(fail_unique),all_matched=True,calls=a.calls)
    pack(base/stage/f'position{L}.json',body)
    print(stage,L,len(unique),failures,round(setup,3),round(elapsed,3),list(zip(ns,nths)),flush=True)
    return dict(L=L,setup=setup,elapsed_s=elapsed)
if __name__=='__main__':
    stage=sys.argv[1]
    if stage=='freeze':
        p=base/'freeze.json'
        if p.exists():assert read(p)==manifest()
        else:pack(p,manifest())
    else:
        if stage=='eval': assert read(base/'freeze.json')==manifest()
        times=[batch(stage,L) for L in spec[stage]]
        pack(base/stage/'timing.json',dict(platform=platform.platform(),python=sys.version,times=times))
