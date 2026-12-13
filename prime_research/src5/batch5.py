"""Reproducible V5 schedule for the one-sided recurrence experiment."""
import json,sys,time
from datetime import datetime,timezone
from pathlib import Path
from plan import ROOT,DATA,digest,pack,read
import leading

HERE=Path(__file__).resolve().parent
DB=DATA/'v5'
DEV=[(26,11,64),(30,14,128)]
EVAL=[(33,16,2048),(35,17,2048),(39,19,1024)]
def folder_for(stage,b): return DB/stage/str(b)
def spec():
    paths=[HERE/'leading.py',HERE/'batch5.py',HERE/'strike.cpp',ROOT/'requirements.txt',
           ROOT/'requirements-v5.txt',*sorted((ROOT/'src').glob('*.py'))]
    old=[DATA/(d+'freeze.json') for d in ('','v2/','v3/','v4/')]
    seen={b for p in old for mode in ('dev','eval') for group in read(p)[mode].values() for b,n in group}
    assert seen.isdisjoint(b for b,h,n in EVAL)
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),version=5,dev=DEV,eval=EVAL,
      setup='Triples=(b,log2(H),total blocks). X=2^b. v5_offsets. Half of randomly selected paired '
            'blocks provide the observations, the other (disjoint both anchor and target) half '
            'are for scoring only. Both are exact segment sieves followed by rounded FFT counts. '
            'Lag h0 = X/2+2*((b+271)*199 mod X/1024), 0 <= h-h0 < H, h even. '
            'Anchor prime / prime with preceding twin / prime with another prime within 8 below. '
            'Normalized by sum of #anchors in each block divided by log of block midpoint+h0. '
            'Predict the density per anchor. This does not forecast the number of anchors.',
      forecasts='Note 26. D=floor(sqrt(H)), R=floor(H^(1/3)), taper 128/35*sin(pi*(t-1))^8 on [1,2]. '
            'K uses only past lags with d>D, no anchor coordinates or labels or h0 as model inputs. '
            'Handcrafted baselines parity 2, lagged tapered mean (q=1 with parity factor), '
            'standard HL to p=100003 using the known coordinates, HL with recurrence on residuals. '
            'No fitting. RMSE for prime anchor primary, MAE, R^2 and worst error descriptive. '
            'All shifts are dependent. No independent sample test or individual position forecast.',
      policy='Local precommitment without trusted timestamp. Save forecast before check pass. '
             'Any further exploration is descriptive, not another test on the same data.',
      sha256={p.relative_to(ROOT).as_posix():digest(p) for p in paths+old})
def check():
    obj=read(DB/'freeze.json')
    assert obj['eval']==json.loads(json.dumps(EVAL))
    for key,want in obj['sha256'].items():
        if digest(ROOT/key)!=want: raise RuntimeError('precommit mismatch '+key)
def freeze():
    if (DB/'freeze.json').exists() or (DB/'eval').exists():
        raise RuntimeError('existing evaluation')
    for b,h,n in DEV:
        assert read(folder_for('dev',b)/'score.json')['prime']['law']['n']==1<<(h-1)
    pack(DB/'freeze.json',spec())
    check()
    print('SHA256',digest(DB/'freeze.json'))
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='freeze': freeze()
    elif mode in ('dev','eval'):
        if mode=='eval': check()
        tick=time.perf_counter()
        for b,h,n in DEV if mode=='dev' else EVAL:
            folder=folder_for(mode,b)
            if (folder/'check.npy').exists():
                raise RuntimeError('existing labels, use a fresh reproduction folder')
            cfg=leading.schedule(mode,b,h,n)
            leading.run(cfg,folder)
        print('total_s',time.perf_counter()-tick)
    else: raise ValueError(mode)
