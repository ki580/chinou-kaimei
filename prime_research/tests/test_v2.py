"""Small independent checks using trial division and explicit dictionaries."""
import sys,unittest
from pathlib import Path
from collections import Counter,defaultdict
from math import log,isqrt
import random
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/p) for p in ('src','src2')]
import oracle2,memory2,budget2
from core import primes_le
from batch2 import check,DB

def factor(y):
    for d in range(2,isqrt(y)+1):
        if y%d==0: return d
    return 0

def prime(y): return y>=2 and not factor(y)
def next_d(x): return next(j for j in range(1,2000) if prime(x+j))

class Extended(unittest.TestCase):
    def test_oracle(self):
        rg=random.Random(1188)
        for b in [13,19,24]:
            X=1<<b
            par=oracle2.parameters(b)
            for x in (X+rg.randrange(X) for _ in range(60)):
                obs=oracle2.live(x,par)
                for sign,labels in zip([-1,1],obs[1:]):
                    for i,p in enumerate(labels,1):
                        y=factor(x+i*sign)
                        if p<0: self.assertGreater(y,par['z'])
                        else: self.assertEqual(y,p)
                pred=oracle2.predict(obs,par)
                d=next_d(x)
                for key,(q,h,y,g,reason) in pred.items():
                    if reason=='cap': continue
                    if y is not None: self.assertEqual(y,x)
                    self.assertEqual(g,d)
                    if key in ['hybrid','bit','full','square']:
                        step=1 if key in ['hybrid','bit'] else -1
                        expected=sum(all((x+step*j)%p for p in primes_le(par['v'])) for j in range(1,h+1))
                        self.assertEqual(expected,q)
                self.assertLessEqual(pred['hybrid'][0],pred['bit'][0])
    def test_budget(self):
        for b in (12,17,23):
            X=1<<b
            spec=budget2.specification(b)
            for x in range(X,X+1000):
                obs=budget2.observation(x,spec)
                for a,item,li in zip(obs,spec["plans"].values(),budget2.guesses(obs,spec)):
                    self.assertLessEqual(log(item['M']),item['budget'])
                    self.assertEqual([d for d in range(1,li[-1]+1) if
                        all((x+d)%p for p in item['primes'])],li)
                    d,H,_=budget2.label(x,li[-1])
                    self.assertEqual(d,next_d(x) if next_d(x)<=li[-1] else 0)
                    if d: self.assertIn(d,li)
    def test_memory(self):
        b=13
        X=1<<b
        p,ntr=memory2.block(b)
        self.assertEqual(p[memory2.K:-1].tolist(),[y for y in range(X,2*X) if prime(y)])
        data=memory2.study(b,p,ntr)
        for mode in data['modes'].values():
            M=mode['M']
            K=memory2.K
            prev=[[2,2] for _ in p]
            for row in mode['rows']:
                k=row['k']
                full=defaultdict(Counter)
                train=defaultdict(Counter)
                def key(i):
                    return (p[i]%M,tuple(p[j+1]-p[j] for j in range(i-k,i)))
                for i in range(K,len(p)-1):
                    g=p[i+1]-p[i]
                    full[key(i)][g]+=1
                    if i<K+ntr: train[key(i)][g]+=1
                n=data['n']
                self.assertEqual(len(full),row['distinct'])
                self.assertEqual(sum(max(L.values()) for L in full.values()),row['oracle_hit'])
                self.assertEqual(sum(sum(L.values()) for L in full.values() if len(L)==1),row['certain'])
                self.assertEqual(sum(sum(L.values())==1 for L in full.values()),row['unique'])
                h=sum(v*log(sum(L.values())/v) for L in full.values() for v in L.values())/n
                self.assertAlmostEqual(h,row['H'])
                for u,T in enumerate([1,8]):
                    hit=0
                    for i in range(K+data['test_start'],len(p)-1):
                        L=train[key(i)]
                        if sum(L.values())>=T: prev[i][u]=min(g for g,w in L.items() if w==max(L.values()))
                        hit+=int(prev[i][u]==p[i+1]-p[i])
                    self.assertEqual(hit,row['trained_hit'+('8' if u else '')])
    def test_manifest(self):
        if (DB/'freeze.json').exists(): check()

if __name__=='__main__': unittest.main()
