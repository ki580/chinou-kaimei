"""Independent verification of the critical-window experiment."""
from pathlib import Path
import random, sys, unittest
from itertools import product
from math import isqrt, log, exp
from collections import Counter,defaultdict
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/p) for p in ('src','src3')]
import critical as c
import batch3

def prime(y): return y>=2 and all(y%k for k in range(2,isqrt(y)+1))
def gap(y,d=1):
    j=1
    while not prime(y+d*j): j+=1
    return j
def past(y,a):
    seq=[]
    for i in range(a):
        h=gap(y,-1)
        seq.insert(0,h)
        y-=h
    return seq

class Critical(unittest.TestCase):
    def test_manifest(self):
        if (batch3.DB/'freeze.json').exists(): batch3.check()
    def test_positions(self):
        r=random.Random(3200)
        for a in range(4):
            for scatter in [False,True]:
                b=19
                v,w=c.config(b,a)
                x=(1<<b)+r.randrange(1<<b)
                x+=gap(x)
                base,J,U=c.visible(x,a,scatter,w,r)
                self.assertEqual(past(x,a),U)
                self.assertEqual(base & sum(1<<j for j in J),0)
                def reference():
                    for bits in product([0,1],repeat=w):
                        y=base+sum(bit<<j for j,bit in zip(J,bits))
                        if prime(y) and past(y,a)==U: yield y
                true=sorted(reference())
                shifts,gaps,fixed,adaptive,nodes,h,sigma=c.predicted((base,J,U))
                self.assertEqual(true,[base+t for t in shifts])
                self.assertEqual(gaps,[gap(y) for y in true])
                k=true.index(x)
                self.assertGreater(sigma,0)
                for j in range(c.DEPTH+1):
                    res=c.policy(fixed,j,gaps,k)
                    grouped=defaultdict(list)
                    def key(y): return tuple((y>>p)&1 for p in J[w-j:])
                    for y in true: grouped[key(y)].append(gap(y))
                    N=len(true)
                    self.assertEqual(res['N'],len(grouped[key(x)]))
                    self.assertAlmostEqual(res['id'],len(grouped)/N)
                    self.assertAlmostEqual(res['g_opt'],sum(max(Counter(z).values()) for z in grouped.values())/N)
                    self.assertAlmostEqual(res['H_id'],sum(len(z)*log(len(z)) for z in grouped.values())/N)
                    details=[c.policy(adaptive,j,gaps,t) for t in range(N)]
                    self.assertAlmostEqual(details[k]['g_opt'],sum(it['g_mode_hit'] for it in details)/N)
                    self.assertAlmostEqual(details[k]['id'],sum(it['ID_hit'] for it in details)/N)
                    self.assertLessEqual(details[k]['id'],min(1,2**j/N))
    def test_cap(self):
        for rate in (.001,.08,.3,1,3,6):
            for j in range(6):
                K=1<<j
                z=rate*K
                p=exp(-z)
                s=0
                for k in range(1200):
                    s+=p*min(k,K)
                    p*=z/(k+1)
                self.assertAlmostEqual(c.capped(rate,K),s/z)
                if j==0: self.assertAlmostEqual(c.capped(rate,1),c.phi(rate))
    def test_columns(self):
        n=7
        v=[sum(((k>>i)&1)<<k for k in range(1,1<<n)) for i in range(n)]
        paths,_=c.tree(v,list(range(1,1<<n)))
        for d in range(c.DEPTH+1):
            self.assertEqual(len(c.groups(paths,d)),min(n,1<<d))

if __name__=='__main__': unittest.main()
