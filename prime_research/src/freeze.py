"""Record the first evaluation specification before generating held-out centers.
A local digest is an audit trail for reproduction, not a trusted timestamp.
"""
from datetime import datetime,timezone
from batch import *
from plan import *

def spec():
    objects=sorted((ROOT/'src').glob('*.py'))+[ROOT/'requirements.txt',DATA/'forward_model.json']
    return dict(created_utc=datetime.now(timezone.utc).isoformat(),
        version=1,dev=DEV,eval=EVAL,schedules={w:schedule('eval',w) for w in WORLDS},
        sample='With replacement. SHA-256 of phase-study-2026-v1/{world}/{stage}/{b}/{stream}. '
               'World mask also supplies channels. Prime-origin gaps also supplies queries. '
               'b is log2(X), not the number of bits in x.',
        original_laws={
          'forward':'Use the first survivor, at most two survivors, last, a uniform choice, a fixed displacement 1, '
            'middle, and the smoothed development classifier. Hits require an actual displacement within H. '
            'Report unconditional and within-window proportions, Wilson intervals, paired differences, '
            'q*(1-exp(-H*V)) and independent thinning using integrated density as a finite heuristic.',
          'mask':'Smallest H where the product of all one-missing-residue moduli is >= X. '
            'Compare H/(L ell^2) and iid coupon estimate. At positive short windows predict a prime '
            'up to b=511 or report outside. Never count abstention as a hit.',
          'phases':'Same analysis of minimum H with independent uniform phases, no planted location. '
            'Test whether a consistent position in range explains all phases.',
          'channels':'Same x as mask. Recover via CRT on factor names with slots R=1,2,3,all. '
            'Forecasts from D_R, leading asymptotics, and finite independent-slot approximation. '
            'For all slots use exact phase mean and normal 90% interval with and without continuity correction.',
          'gaps':'On uniform primes recover threshold k by singleton and full predictions at '
            'ceil(L/ell),ceil(L),ceil(L*ell/2),ceil(L*ell),ceil(2.2L*ell)+1. '
            'Use CRT, bounded branch and lattice, check full past on multiple solutions. '
            'Three future prime displacements or abstain. Compare to first phase survivor for one displacement.',
          'queries':'Rank and first observed prime among w-survivors or using extra factor observations '
            'up to z in 4L, mean divided by B. This counts oracle probes only.',
          'independent':'Find exact first unique localization among independent previous prime observations, '
            'for full primality plus range, congruences, and singleton product. Normalize by scales in theorem 4.'
        },
        policy='Every certified answer must equal ground truth. No fit on evaluation data. '
        'Censored threshold quantiles include only measured cases. Exact equality to asymptotic constants '
        'at these finite scales is not assumed. Other analyses are exploratory.',
        sha256={f.relative_to(ROOT).as_posix():digest(f) for f in objects})

if __name__=='__main__':
    if (DATA/'freeze.json').exists() or (DATA/'eval').exists():
        raise RuntimeError('Do not overwrite the original record')
    for w in WORLDS:
        for b,n in schedule('dev',w):
            if read(dest('dev',w,b)/'score.json')['n']!=n: raise RuntimeError(f"missing dev: {w}/{b}")
    pack(DATA/'freeze.json',spec())
    check_eval('eval')
    print('SHA256',digest(DATA/'freeze.json'))
