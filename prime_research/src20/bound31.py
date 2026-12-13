"""Independent rational counterexample search for the estimates of sections 511--519.

Usage: python src20/bound31.py 5 1/400
Only necessary constraints enter this search. SAT does not imply a counterexample
to the arithmetic conclusion. UNSAT rules out these limiting exponents.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations
import z3 as z,sys, time

def bits(mask):
    while mask:
        j=mask&-mask
        mask-=j
        yield j
def scalar(v):
    return Fr(v.as_long()) if z.is_int_value(v) else v.as_fraction()
def num(f):
    return z.RealVal(f.numerator)/f.denominator
def search(n,eps,timeout=120000,strengthen=False):
    t0=time.perf_counter()
    k=n//2;target=k-eps
    B=(1<<n)-1
    nodes=tuple(bits(B))
    edges=[e for e in range(1,B+1) if e.bit_count()>1]
    X={e:z.Real('x'+str(e)) for e in edges}
    W={j:z.Real('w'+str(j)) for j in nodes}
    def val(edge_ids):
        return z.Sum([X[e] for e in edge_ids]+[z.RealVal(0)])
    def weight(mask):
        return val([e for e in X if e&mask==mask])
    pair={a+b:weight(a+b) for a,b in combinations(nodes,2)}
    S=z.SolverFor("QF_LRA")
    S.set('timeout',timeout)
    for x in X.values(): S.add(x>=0)
    for j,w in W.items():
        S.add(w>=0,w<=1,w<=weight(j))
    S.add(z.Sum(list(W.values()))>=num(2*target))
    if n%2:
        # Relabel a minimizer of the within-parts weight.
        Y=(1<<k)-1
        def inner(a):return val([e for e in X if e&a in (e,0)])
        i0=inner(Y)
        for m in range(1,B):
            if m.bit_count()==k:S.add(inner(m)>=i0)
        S.add(z.Sum([1-W[j] for j in bits(Y)]+[X[e]*((e&Y).bit_count()-1) for e in X if (e&Y).bit_count()>=2])<=num(eps))
        if strengthen and n>=7:
            # Heavy arrows crossing the original split end at at most one vertex on
            # each side. Relabel those (or any if absent) as last on their side.
            unsafeX,unsafeY=nodes[-1],nodes[k-1]
            def defect(m):
                return z.Sum([1-W[j] for j in bits(m)])
            def overlap(m):
                return z.Sum([X[e]*((m&e).bit_count()-1) for e in X if (m&e).bit_count()>=2]+[z.RealVal(0)])
            def swap(U,i):
                V=B-U-i
                T=(k+1)*num(eps)+defect(U)+3*overlap(U)
                S.add(z.Or(T>=1,defect(V)+overlap(V)<=T))
            for i in bits(B-Y-unsafeX):
                swap(Y,i)
            for i in bits(Y-unsafeY):
                for x in bits(B-Y):
                    swap(B-Y-x,i)
        if strengthen and n==5:
            for a in pair:S.add(pair[a]<=num(Fr(1,2)+eps))
        for i,j in zip(nodes,nodes[1:]):
            if (i&Y)>0 and j&Y==0:continue
            if strengthen and n>=7 and j in [unsafeX,unsafeY]:continue
            S.add(W[i]>=W[j])
        for a,b in combinations(pair,2):
            if a&b==0:
                S.add(z.Or(pair[a]<=num(eps),pair[b]<=num(eps),pair[a]+pair[b]<=num(1+eps)))
    else:
        for a in pair:S.add(pair[a]<=num(eps))
        for i,j in zip(nodes,nodes[1:]):S.add(W[i]>=W[j])
    # A nonzero subsum can only have primes of the cut in its denominator.
    for m in range(1,B):
        if m.bit_count()==1:continue
        c=val([e for e in edges if 0<e&m<e])
        S.add(z.Or([W[j]<=c for j in bits(m)]))
    @lru_cache(None)
    def ids(a,b):
        # Those e containing bit a and no vertex outside b.
        return tuple(e for e in edges if e&a and e&b==e)
    @lru_cache(None)
    def touching(a,b):
        return tuple(e for e in edges if e&a and e&b)
    @lru_cache(None)
    def separate(a,b):
        return tuple(e for e in edges if e&b==a)
    P=0
    for it in range(2001):
        status=S.check()
        if status!=z.sat:
            print(n,eps,status,'queries',it+1,'added',P,'time',round(time.perf_counter()-t0,3),flush=True)
            if status==z.unknown:print(S.reason_unknown())
            return str(status)
        sol=S.model()
        x={e:scalar(sol[v]) for e,v in X.items()}
        w={j:scalar(sol[v]) for j,v in W.items()}
        def total(ids):return sum((x[e] for e in ids),Fr(0))
        # For each partition minimize the two terms of F independently over
        # orders. Build from the end for X and from the beginning for Y.
        @lru_cache(None)
        def ordY(m):
            if not m:return Fr(0),()
            rows=[]
            for j in bits(m):
                v,o=ordY(m-j)
                rows.append((v+max(0,w[j]-total(touching(j,m-j))),(j,)+o))
            return min(rows)
        @lru_cache(None)
        def ordX(m,Xmask):
            if not m:return Fr(0),()
            rows=[]
            for i in bits(m):
                v,o=ordX(m-i,Xmask)
                rows.append((v+max(0,total(ids(i,m))-total(separate(i,Xmask))),o+(i,)))
            return min(rows)
        bad=[]
        for a in range(B+1):
            v,o=ordX(a,a)
            t,p=ordY(B-a)
            if v+t<target:bad.append((v+t,a,o,p))
        if not bad:
            print(n,eps,'SAT-relaxation','queries',it+1,'added',P,'time',round(time.perf_counter()-t0,3))
            mask=lambda e:''.join(str(j.bit_length()) for j in bits(e))
            print('w',*[str(w[i]) for i in nodes])
            print('x',[(mask(e),str(x[e])) for e in edges if x[e]])
            return 'sat'
        for _,a,o,p in sorted(bad)[:20]:
            parts=[]
            m=0
            for i in o:
                m+=i
                parts.append(val(ids(i,m))-val(separate(i,a)))
            m=B-a
            for j in p:
                m-=j
                parts.append(W[j]-val(touching(j,m)))
            S.add(z.Sum([z.If(v<=0,0,v) for v in parts])>=num(target))
            P+=1
        if it%100==99:print(n,eps,'query',it+1,'added',P,'time',round(time.perf_counter()-t0,3),flush=True)
    raise RuntimeError('Too many queries')
if __name__=='__main__':
    search(int(sys.argv[1]),Fr(sys.argv[2]),strengthen='swap' in sys.argv[3:])
