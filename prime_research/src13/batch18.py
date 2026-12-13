"""V18 preregistered comparisons; python src13/batch18.py dev|freeze|eval|report."""
from plan import ROOT, DATA, pack, read, randgen, digest, emit, load_rows
from active import tight, passive, minimum, independent
from core import prime, singletons, next_exact
import sys, time, hashlib, os, math, statistics as st, platform, json
from multiprocessing import get_context
import gmpy2,flint

DEV=[(45,32),(86,12),(126,4),(161,2)]
EVAL=[(48,1024),(85,256),(125,96),(159,64),(211,24),(347,8)]
DIR=DATA/'v18'
FILES=['src/core.py','src/plan.py','src13/active.py','src13/batch18.py']
def freeze():
    return dict(dev=DEV,eval=EVAL,seed='phase-study-2026-v1/18/{role}/{stage}/{bits}/{index}',
                success='x exact and next four displacements exact. Fixed query caps. No retries.',
                hypothesis='P-1 labels suffice for the tight query rule; counts approx independent-geometric model; compare to all-singletons uniform and presieved.',
                sha256={f:digest(ROOT/f) for f in FILES})
def task(arg):
    stage,b,i=arg
    X=1<<b
    rng=lambda name:randgen(stage,'18/'+name,b,i)
    x=rng('input').randrange(X,2*X)
    def ask(j):
        assert 1<=j<=X//2
        # GMP is a cheap one-sided filter. A positive receives a proof test.
        n=x-j
        return bool(gmpy2.is_prime(n,8) and prime(n))
    out={'b':b,'i':i}
    times={}
    for mode,fn in [('tight',tight),('passive',passive)]:
        t0=time.process_time()
        r,marks=fn(X,ask,rng(mode),200*b*b)
        times[mode]=time.process_time()-t0
        t0=time.process_time()
        if r['ok']:
            assert r['x']==x
            c=singletons(marks,len(marks)+1,X)
            assert c.modulus>=X and c.unique(X,2*X)==x
            # Independent GMP check in addition to the exact forward scan.
            n=x
            truth=[]
            for _ in range(4):
                n=int(gmpy2.next_prime(n))
                assert prime(n)
                truth.append(n-x)
            assert list(r['future'])==truth
        times[mode+'_verify']=time.process_time()-t0
        out[mode]=r
        out[mode+'_marks']=marks
    out['xtrue']=x
    return out,times
def execute(stage):
    if stage=='eval':
        assert read(DIR/'freeze.json')==json.loads(json.dumps(freeze()))
    folder=DIR/stage
    start=time.perf_counter()
    rows={}
    with get_context('spawn').Pool(int(os.environ.get('P18_WORKERS','4'))) as pool:
        for b,count in (EVAL if stage=='eval' else DEV):
            st0=time.perf_counter()
            a=list(pool.imap(task,[(stage,b,i) for i in range(count)],chunksize=1))
            folder.mkdir(parents=True,exist_ok=True)
            dest=folder/f'{b}.jsonl.gz'
            emit(dest,(r for r,t in a))
            profile=dict(seconds=time.perf_counter()-st0,sha256=digest(dest),trials=count,
                     cpu={k:sum(t[k] for r,t in a) for k in a[0][1]})
            rows[b]=profile
            print(b,profile,flush=True)
            pack(folder/'timing.json',dict(elapsed=time.perf_counter()-start,bits=rows,
                 python=platform.python_version(),flint=flint.__version__,gmp=gmpy2.version()))
            stats(folder,b)
def stats(folder,b):
    file=folder/f'{b}.jsonl.gz'
    a=list(load_rows(file))
    stats=dict(b=b,n=len(a),independent=independent(1<<b))
    L=b*math.log(2); v=math.log(L)
    for mode,key in (('tight','n'),('passive','n'),('passive','raw')):
        name='uniform' if key=='raw' else mode
        rows=[r[mode] for r in a]
        x=[r[key] for r in rows]
        ks=[r['k'] for r in rows]
        stats[name]=dict(ok=sum(r['ok'] for r in rows),k=st.mean(ks),q=st.mean(x),sd=st.stdev(x),
                    q_constant=st.mean(x)*v/L**2,raw=st.mean(r['raw'] for r in rows),
                    qmedian=st.median(x),q90=sorted(x)[math.ceil(.90*len(x))-1],qmax=max(x))
    diff=[r['passive']['n']-r['tight']['n'] for r in a]
    stats['contrast']=dict(paired=st.mean(diff),se=st.stdev(diff)/math.sqrt(len(diff)),
                           wins=sum(d>0 for d in diff),ties=diff.count(0))
    f=stats['independent']
    stats['z']=dict(mean=(stats['tight']['q']-f['m'])/math.sqrt(f['var']),sd=stats['tight']['sd']/math.sqrt(f['var']))
    print(stats,flush=True)
    pack(folder/f'{b}.json',stats)
    return stats
if __name__=='__main__':
    verb=sys.argv[1]
    if verb=='freeze':
        if (DIR/'freeze.json').exists(): assert read(DIR/'freeze.json')==json.loads(json.dumps(freeze()))
        else: pack(DIR/'freeze.json',freeze())
    elif verb in ['dev','eval']: execute(verb)
    elif verb=='report': pack(DIR/'summary.json',[stats(DIR/'eval',b) for b,n in EVAL])
    else: raise SystemExit(2)
