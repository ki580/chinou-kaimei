"""A genuinely out-of-sample test of the spectral formula for the conditional mean."""
import math, numpy as np, time, sys
import spectrum as sp
from mean25 import fast
from plan import ROOT, DATA, digest, read, pack, randgen
DIR=DATA/'v26'
J=[0,3,5,7,15,31,63,127,255,511,1023,2047,4095]
def select():
    used={int(a)//2 for a in read(DATA/'v25/eval.json')}
    sets={'block':[k for k in range(100001,165537) if k not in used]}
    for b,n in [(22,2048),(25,384)]:
        rng=randgen('eval','26/k',b)
        t=set()
        while len(t)<n:
            k=rng.randrange(1<<b,2<<b)
            if k not in used:t.add(k)
        sets['rand'+str(b)]=sorted(t)
    return sets
def freeze():
    sets=select()
    ks=np.array(sum(sets.values(),[]),dtype=np.int64)
    assert len(set(ks))==len(ks)
    t=time.perf_counter()
    table,powers,zero=sp.build(max(J))
    dt=time.perf_counter()-t
    print('build',dt,'num',len(table),'storage',sum(a.nbytes for a in table.values()),'zero',zero,flush=True)
    t=time.perf_counter()
    pred=dict(sp.predict(ks,table,J))
    dp=time.perf_counter()-t
    print('predict',dp,'ks',len(ks),flush=True)
    a={str(q):table[q].tolist() for q in table if q<12}
    check={str(j):math.fsum(v for q,v in powers.items() if q<=j) for j in J}
    DIR.mkdir(exist_ok=True)
    np.savez(DIR/'forecasts.npz',k=ks,**{'f'+str(j):p for j,p in pred.items()})
    rec=dict(bounds=J,sets={s:len(v) for s,v in sets.items()},first=a,var=check,zero=zero,memory=sum(a.nbytes for a in table.values()),
             build=dt,predict=dp,src={p:digest(ROOT/p) for p in ('src20/batch26.py','src20/spectrum.py','src20/mean25.py','src20/mean25.cpp','data/v26/forecasts.npz','data/v25/freeze.json')},
             target='A3(2k)/Sigma(2k)-2k+log(2k)+G',metric='RMSE, MAE and maximum absolute error of precomputed F_j(k). Check q=3,5,7 projections incl. Legendre at 7.')
    pack(DIR/'freeze.json',rec)
def evaluation():
    meta=read(DIR/'freeze.json')
    assert all(digest(ROOT/f)==x for f,x in meta['src'].items())
    src=np.load(DIR/'forecasts.npz')
    ks=src['k']
    res={}
    lo=0
    wall=[]
    for name,n in meta['sets'].items():
        sl=slice(lo,lo+n)
        lo+=n
        k=ks[sl]
        t=time.perf_counter()
        z=fast(2*k,read(DATA/'v25/freeze.json')['B'])
        dt=time.perf_counter()-t
        wall.append(z)
        r=z-2*k+np.log(2*k)+sp.G
        results={}
        rms=lambda a:float(np.mean(a*a)**.5)
        for j in J:
            u=src['f'+str(j)][sl]
            e=r-u
            im=int(np.argmax(abs(e)))
            results[j]=dict(mean=float(np.mean(e)),mae=float(np.mean(abs(e))),rmse=rms(e),max=[int(k[im]),float(e[im])],pred_rms=rms(u))
        proj={q:[float(r[k%q==j].mean()) for j in range(q)] for q in (3,5,7)}
        chi=np.array([0,1,1,-1,1,-1,-1])
        leg=float(np.mean(r*chi[k%7])*7/6)
        print(name,rms(r),'secs',dt,'rms',[(j,round(t['rmse'],6)) for j,t in results.items()], 'chi7',leg,flush=True)
        res[name]=dict(times=dt,metrics=results,projection=proj,legendre7=leg)
    np.savez(DIR/'ratios.npz',k=ks,ratio=np.concatenate(wall))
    pack(DIR/'summary.json',dict(groups=res,out=digest(DIR/'ratios.npz')))
if __name__=='__main__':{'freeze':freeze,'eval':evaluation}[sys.argv[1]]()
