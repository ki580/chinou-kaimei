"""Post-freeze diagnostics. Counts are only accessed by evaluate().
Floating-point sensitivity in ratios() is an experiment, not an error guarantee.
"""
from batch30 import *
from moment30 import sigma
import flint as fl
def ratios():
    M,K=load()
    print('j','min/med/max/std in upper half','n','free ratio','radius for 1e-12 sensitivity','tri','quad')
    fl.ctx.prec=112
    A=fl.arb
    s=sigma(np.arange(1,len(M[0])+1))
    for j in range(3,11):
        i=j-2
        h=len(M[i])
        n=h*2+2
        lo=min(h//2,4096)
        n=min(n,[0,0,0,8194,4098,1282,602,330,238,174,146][j])
        k=(n-1)//2
        ms=[A(1),A(n)]
        for r in range(2,j+1):
            t=r*(r-1)*math.fsum(u*(n-2*d)*v for d,(u,v) in enumerate(zip(s[:k],M[r-2][:k]),1))
            ms.append(A(t,1e-12*t))
        p=[0]
        for r in range(1,j+1):
            p.append(ms[r]-sum(math.comb(r-1,l-1)*p[l]*ms[r-l] for l in range(1,r)))
        z=p[j]*p[1]**(j-2)/(p[2]**(j-1)*math.factorial(j-1))
        w=float(z.mid())
        if j<len(M):
            h=len(M[j])
            g=K[j]*K[1][:h]**(j-2)/(np.where(K[2][:h],K[2][:h],1.)**(j-1)*math.factorial(j-1))
            g=g[h//2:]
            msg=np.round([np.min(g),np.median(g),np.max(g),np.std(g)],6)
        else:msg='-'
        print(j,msg,n,round(w,8),'%.2g'%float(z.rad()),round(2*1.5**(j-1)/(j+1),8),round(Q@X**(j-1),8))
    print('nodes',X,'mass',Q)
def evaluate():
    y=check()
    results=[]
    times=0.
    alltvs={}
    ds={}
    normnoise=[]
    print('jumps',b.J)
    for bits in BITS:
        r=read(DIR/f'result{bits}.json')
        assert r['sha256']==digest(DIR/f'counts{bits}.npz')
        hist=np.load(DIR/f'counts{bits}.npz')['hist'].astype(float)
        obs=hist.sum(axis=0)/r['primes']
        p=np.load(DIR/f'pred{bits}.npz')
        assert all(np.min(p[k])>=0 and np.max(abs(p[k].sum(axis=1)-1))<1e-12 for k in r['tv'])
        assert all(np.max(abs(np.sum(abs(p[k]-obs),axis=1)*.5-r['tv'][k]))<1e-13 for k in r['tv'])
        print(bits,r['primes'],r['ell'],'sec',round(r['seconds'],2),'max',r['largest'])
        times+=r['seconds']
        # Adjacent strata, 4-block balanced split (+--+), adjusted for midpoint logs by reference.
        sign=np.array([1,-1,-1,1]*(N//4))
        def half(a):
            v=a[0]
            return normalize(hist[v].sum(axis=0))-normalize(predict(p['ell'][v],False)['q8'])
        delta=(half(np.where(sign==1))-half(np.where(sign==-1)))/2
        noise=.5*np.abs(delta).sum(axis=1)
        normnoise.append(noise)
        print('tv 1e5 q8',np.round(np.array(r['tv']['q8'])*1e5,3),'half',np.round(1e5*noise,3))
        print('D3',*(k+' %.8f'%r['D3'][k] for k in ['obs','jackknife_se','mean','binom','tri','quad','t2','t3','q8']))
        for name,t in r['tv'].items():
            alltvs.setdefault(name,[]).append(t)
            ds.setdefault(name,[]).append([r['contrast'][name][k] for k in ['delta','se']])
        results.append(r)
    print('total',sum(r['primes'] for r in results),'seconds',times)
    print('noise',np.round(1e5*np.mean(normnoise,axis=0),3),np.mean(normnoise))
    for name,t in alltvs.items():
        delta,se=np.array(ds[name]).transpose(1,0,2)
        f=[y['mass'][str(i)][name] for i in BITS]
        print(name,'TV 1e5',np.round(np.mean(t,axis=0)*1e5,3),'mean',round(np.mean(t)*1e5,4),
             'd+/d- 2se',np.sum(delta>2*se),np.sum(delta<-2*se),'rawerr/neg','%.3g'%max(np.max(abs(np.array(a['mass'])-1)) for a in f),
             '%.2g'%max(max(a['negative']) for a in f))
if __name__=='__main__':{'ratios':ratios,'evaluate':evaluate}[sys.argv[1]]()
