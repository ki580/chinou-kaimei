"""Run the two held-out studies described in notes 27-29."""
from datetime import datetime,timezone
import sys,time
from pathlib import Path
from plan import ROOT,DATA,digest,pack,read
import mirrors,carrier

DB=DATA/'v6'
DEV=dict(mirror=[[34,48,[17,20,23],[16,32,64,128,256,512]],
                 [54,48,[19,22,25],[16,32,64,128,256,512]]],
         carrier=[[30,14,128,[32,128,512,2048]]])
EVAL=dict(mirror=[[b,512,[19,22,25],[16,32,64,128,256,512]] for b in (53,56)],
          carrier=[[43,18,1536,[32,128,512,2048,8192,16384,32768]]])
def folder(stage,name,b):return DB/stage/f'{name}{b}'
def spec():
    old=[DATA/(d+'freeze.json') for d in ('','v2/','v3/','v4/','v5/')]
    seen={b for p in old[:4] for mode in ('dev','eval') for group in read(p)[mode].values() for b,n in group}
    seen.update(b for mode in ('dev','eval') for b,h,n in read(old[4])[mode])
    assert seen.isdisjoint(x[0] for group in EVAL.values() for x in group)
    paths=[*old,ROOT/'requirements.txt',ROOT/'requirements-v5.txt',
           *sorted((ROOT/'src').glob('*.py')),*sorted((ROOT/'src5').glob('*.py')),
           *sorted((ROOT/'src6').glob('*.py')),ROOT/'src5/strike.cpp',
           ROOT/'src6/countpairs.cpp',ROOT/'tests/test_v6.py']
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=6,dev=DEV,eval=EVAL,
        mirror='[b,n,width exponents,center counts]. X=2^b. Uniform prime x in [5X/4,7X/4), '
          'with replacement. Only counts of primes at both x-j-t and x-j+t are supplied, for '
          'j=1..m, X/8 <= t < X/8+2^w. All powers w use the same starts. No primality test on '
          'decoded coordinates. Use scores for residues up to the first odd prime at which the '
          'primorial exceeds 2X. Compare CRT and top 128 lists rescored by primes through 251. '
          'Primary: hidden coordinate accuracy for w=25,m=128, list. Also error profile, '
          'fraction firing, next gap predicted by first surviving positive offset, same when '
          'true residues are given, and decoded-coordinate plus conventional exact tests. '
          'Next gap scored conditionally on getting coordinate right and also without this condition. '
          'This finite decoder uses a different regime and a different algorithm than theorem 28a.',
        carrier='[b,log2(H),n,memory lengths]. prime-pair counts as v5, evaluation prefix dev/eval_v6. '
          'Strict lags 1 to N measured on the even sublattice. Prediction at h uses observation '
          'block counts up to h-2, with all held-out blocks distinct. Compare raw/log linear '
          'coefficients from covariance cut at p<=2000003, with no noise or diagonal noise '
          '2/norm for raw and 0.5/norm for log. Primary: RMSE for regularized log at N=32768 '
          'relative to unregularized log, v5 law, HL cutoff 100003 with known h. Report also '
          'parity 2, mean, odd-denominator kernel and all memory lengths and transformations.',
        policy='Development buckets reused only for checks. Local hash, no trusted timestamp. '
          'Save forecasts before evaluation. Repeated shares/dependencies, not iid replications.',
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in paths})
def check():
    doc=read(DB/'freeze.json')
    assert doc['eval']==EVAL
    for key,sha in doc['sha256'].items():
        if digest(ROOT/key)!=sha:raise RuntimeError('changed '+key)
def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():raise RuntimeError('existing experiment')
    for k,G in DEV.items():
        for params in G:assert read(folder('dev',k,params[0])/'score.json')
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='freeze':freeze()
    elif mode in ('dev','eval'):
        if mode=='eval':check()
        jobs=DEV if mode=='dev' else EVAL
        tic=time.perf_counter()
        for k in sys.argv[2:] or jobs:
            for params in jobs[k]:
                f=folder(mode,k,params[0])
                if (f/'score.json').exists():raise RuntimeError('existing labels')
                (mirrors if k=='mirror' else carrier).run(mode,*params,f)
        print('total_s',time.perf_counter()-tic)
    else:raise ValueError(mode)
