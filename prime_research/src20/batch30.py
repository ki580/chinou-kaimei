"""Freeze prior to collecting held-out prime data. See law30.py and batch28.py."""
from law30 import *
from concurrent.futures import ThreadPoolExecutor
from plan import randgen
BITS=[49,56,58,61]
N=64
W=1<<34
def schedule(bits):
    rng=randgen('eval','30/blocks',bits)
    step=(1<<bits)//N
    return [[x,x+W] for x in [(1<<bits)+i*step+rng.randrange(step-W-8192) for i in range(N)]]

def freeze():
    assert not (DIR/'freeze.json').exists()
    files=FILES+[ROOT/'src20'/f for f in ['batch30.py','law30.py','batch28.py','moment30.py','moment30.cpp','gap28.cpp','spectrum.py']]
    blocks={}
    meta={}
    for bits in BITS:
        t=perf_counter()
        blocks[bits]=schedule(bits)
        ell=np.log(np.mean(np.array(blocks[bits],float),axis=1))
        raw=predict(ell)
        p={key:normalize(a) for key,a in raw.items()}
        meta[bits]={key:dict(negative=(-a.clip(max=0).sum(axis=1)).tolist(),mass=a.sum(axis=1).tolist()) for key,a in raw.items()}
        path=DIR/f'pred{bits}.npz'
        np.savez_compressed(path,ell=ell,**p)
        files.append(path)
        print(bits,'s',perf_counter()-t,'q8 raw delta',max(abs(1-raw['q8'].sum(axis=1))),flush=True)
    pack(DIR/'freeze.json',dict(blocks=blocks,mass=meta,jumps=b.J.tolist(),sha256={f.relative_to(ROOT).as_posix():digest(f) for f in files},
        primary=['q8','quad','tri'],metrics=['total variation of pooled histogram after clipping and normalizing','sum of squared errors',
        'summed squares relative to q8 and block-paired standard error of contrast',
        'average third derivative from ratios on even d in [mean ell,2 mean ell], compare q8, t2, t3'],
        comment='V28 retained for development. All b here are separate from V28 and V29. No held-out prime statistics enter predictions.'))
def check():
    meta=read(DIR/'freeze.json')
    assert all(digest(ROOT/f)==g for f,g in meta['sha256'].items())
    return meta
def collect(workers=4):
    meta=check()
    for bits in BITS:
        path=DIR/f'counts{bits}.npz'
        if path.exists():
            assert np.load(path)['hist'].shape==(N,len(b.J),len(b.D))
            continue
        tmp=DIR/f'partial{bits}.npz'
        blocks=meta['blocks'][str(bits)]
        rows=[]
        secs=0
        if tmp.exists():
            old=np.load(tmp)
            rows=list(old['hist'])
            secs=float(old['seconds'])
            old.close()
        start=perf_counter()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for a in pool.map(b.count,blocks[len(rows):]):
                rows.append(a)
                print(bits,len(rows),int(a[0].sum()),round(perf_counter()-start,3),flush=True)
                if len(rows)%4==0:
                    newtmp=DIR/f'patch{bits}.npz'
                    np.savez_compressed(newtmp,hist=np.stack(rows),seconds=secs+perf_counter()-start)
                    newtmp.replace(tmp)
        tmp.replace(path)
def D3(p):
    a,x,y,z=p[:4]
    return 6*z/a-6*y*x/a**2+2*(x/a)**3
def evaluate():
    meta=check()
    for bits in BITS:
        y=np.load(DIR/f'counts{bits}.npz')
        h=y['hist'].astype(float)
        counts=h.sum(axis=0)
        total=int(counts[0].sum())
        obs=counts/total
        pred=np.load(DIR/f'pred{bits}.npz')
        ref=pred['q8']
        logs=pred['ell']
        mask=(b.D>=logs.mean())&(b.D<=2*logs.mean())
        def third(p):return np.mean(D3(p[:,mask]))
        tv,l2,contrast,deriv={},{},{},{}
        deriv['obs']=float(third(obs))
        loo=np.array([third(normalize(counts-r)) for r in h])
        deriv['jackknife_se']=float(np.std(loo,ddof=0)*(N-1)**.5)
        print(bits,'observed',total,'sec',float(y['seconds']),'D3',deriv)
        for key in pred.files:
            if key=='ell':continue
            p=pred[key]
            tv[key]=(.5*np.abs(p-obs).sum(axis=1)).tolist()
            l2[key]=((p-obs)**2).sum(axis=1).tolist()
            deriv[key]=float(third(p))
            # +/- mean contrast, exact in expectation for the pooled sample, no independent gap assumption.
            u=(h*(p-ref)).sum(axis=2)
            num=h.sum(axis=2)
            v=u-num*(u.sum(axis=0)/total)
            delta=np.array(l2[key])-np.array(l2['q8'] if 'q8' in l2 else ((ref-obs)**2).sum(axis=1))
            se=2*np.std(v,axis=0,ddof=1)*N**.5/total
            contrast[key]=dict(delta=delta.tolist(),se=se.tolist())
            print(key,'TV 1e-5',np.round(1e5*np.array(tv[key]),3),'D3',round(deriv[key],6))
        pack(DIR/f'result{bits}.json',dict(primes=total,seconds=float(y['seconds']),largest=[int(b.D[np.nonzero(row)[0][-1]]) for row in counts],ell=float(logs.mean()),tv=tv,l2sq=l2,contrast=contrast,D3=deriv,sha256=digest(DIR/f'counts{bits}.npz')))
if __name__=='__main__':
    {'freeze':freeze,'collect':collect,'eval':evaluate,'check':check}[sys.argv[1]]()
