"""Post-hoc uncertainty estimates for V30, accounting for sampling by stratum.
Compares the original conservative block calculation, adjacent differences and
a reference subtracting the expected change as a function of log(x).
"""
from batch30 import *
def contrast(bits,names):
    result=read(DIR/f'result{bits}.json')
    h=np.load(DIR/f'counts{bits}.npz')['hist'].astype(float)
    T=result['primes']
    p=np.load(DIR/f'pred{bits}.npz')
    g=p['q8']
    e=p['ell']
    d=np.stack([p[key]-g for key in names])
    # The linearized within-block residual is <observed - estimated, pA - pB>.
    u=h-h.sum(axis=2,keepdims=True)*(h.sum(axis=0)/T)
    z=np.einsum('kji,nji->knj',u,d)
    y=[]
    for fan,t in zip(h,e):
        q=dict(generate(t,False))['q8']
        a=fan-(W/t)*q
        v=a-a.sum(axis=1,keepdims=True)*(h.sum(axis=0)/T)
        y.append(np.einsum('ji,nji->nj',v,d))
    y=np.stack(y)
    delta=np.array([result['contrast'][name]['delta'] for name in names])
    def pair(a):
        return 2*((a[1::2]-a[0::2])**2).sum(axis=0)**.5/T
    def allse(a):return 2*np.std(a,axis=0,ddof=1)*N**.5/T
    return np.stack([delta,allse(z),pair(z),allse(y),pair(y)])
def main():
    check()
    names=['HL','shift','binom','t2','t3','t4','t5','tri','quad','q3','q4','q6','t8']
    a=np.stack([contrast(i,names) for i in BITS])
    print('jumps',b.J)
    for name,row in zip(names,a.transpose(2,1,0,3)):
        k,r,s,v,t=row
        d=k.sum(axis=0)
        se=lambda a:(a**2).sum(axis=0)**.5
        print(name, 'delta/se(all, pair, refAll, refPair) median',*[round(np.median(d/se(u)),2) for u in row[1:]])
        print('    adj pairs Z',np.round(d/se(s),2))
        print('    ref pairs Z',np.round(d/se(t),2))
    np.savez_compressed(DIR/'strata.npz',names=names,a=a)
if __name__=='__main__':main()
