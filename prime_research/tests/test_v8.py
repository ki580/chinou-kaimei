import unittest
import itertools
from math import prod,gcd
import numpy as np
from core import primes_le
import batch8 as b
import clocks as c
import verify8 as v
import scores8
from plan import read,load_rows

class CheckClock(unittest.TestCase):
    def test_ratio(self):
        for q,F,R,m,a in [(1,[],[0],30,1),(31,[31],[0,2],1,0),(1,[],[],1,0),(210,[2,3,5,7],[0],1,0)]:
            u=c.public(q,F,R,m,a,1<<48,1<<49,49)
            for cut in [2,5,13,31]:
                y=c.ratio(u,cut)
                for i in range(10):
                    val=1.
                    for p in primes_le(cut):
                        if q%p==0:continue
                        pop=[z for z in range(p) if (m%p or (z-a)%p==0)
                                             and all((z+h*q)%p for h in R)]
                        val*=sum((z+(i+1+u['s'])*q)%p!=0 for z in pop)/len(pop)*p/(p-1)
                    self.assertAlmostEqual(y[i],val)
    def test_survival(self):
        v0=[.2,.5,0,.7]
        y=c.independent(v0)
        expected=np.zeros(5)
        for mask in itertools.product([0,1],repeat=4):
            p=prod(x if hit else 1-x for hit,x in zip(mask,v0))
            expected[mask.index(1) if 1 in mask else 4]+=p
        np.testing.assert_allclose(y,expected)
        with self.assertRaises(ValueError):c.independent([.2,1.01])
    def test_phases(self):
        u=c.public(1,[],[0],1,0,1<<60,1<<61,61,length=1)
        p,se=c.clock(u,1,10000,cut=5)
        h=np.arange(1,u['end']+1)
        q=np.zeros(u['end']+1)
        for x in range(30):
            if gcd(x,30)>1:continue
            good=np.gcd(h+x,30)==1
            q+=c.independent(good*c.rates(u)*30/8)/8
        self.assertTrue(np.all(abs(p-q)<=6*se+1.e-10))
        self.assertTrue(np.all(p[:-1:2]==0))
    def test_horizons(self):
        u=c.public(1,[],[0,2],1,0,2**66,2**67,67)
        models=c.forecast(u,993,256)['models']
        for key,z in models.items():
            self.assertAlmostEqual(sum(z),1.)
            if key!='geom':
                for i,p in enumerate(z[:-1]):
                    self.assertEqual(p>0,(i+3)%6 in (0,2))
    def test_wheel(self):
        for q,F,R,m,a in [(1,[],[0,2],1,0),(11,[11],[0],30,7),(210,[2,3,5,7],[],1,0)]:
            u=c.public(q,F,R,m,a,2**53,2**54,54)
            W=v.W
            ref=[k for k in range(W) if k%m==a and
                 all(gcd(k+h*q,W)==1 for h in R) and gcd(k,gcd(q,W))==1]
            self.assertEqual(v.wheel(q%W,m,a,tuple(R)),ref)
            chunks=[v.sample_chunk(('dev',u,'test8',12))]
            if q==1:v.audit('dev',u,chunks)
            for x in chunks[0]['rows']:
                self.assertTrue(all(v.ok(x+h*q) for h in R))
    def test_check(self):
        for x,q,s,n in [(1019,1,0,103),(421,210,2,500),(2027,103,2,121)]:
            hits=v.check((x,q,s,n))['hits']
            ref=[i for i in range(1,n+1) if v.ok(x+q*(i+s))]
            self.assertEqual(hits,ref)
    def test_overlap_detected(self):
        u=c.public(1,[],[],1,0,1<<68,1<<69,69)
        with self.assertRaises(AssertionError):
            v.audit('dev',u,[dict(rows=[2**68+1,2**68+2],tries=2,cpu_s=0.)])
    def test_no_labels(self):
        u=c.public(31,[31],[0],1,0,1<<48,1<<49,49)
        d=c.forecast(u,4,512)
        gen=v.stream('dev',u,'dummy')
        for i in range(20):next(gen)
        self.assertEqual(c.forecast(u,4,512),d)
        self.assertEqual(d['public'],u)
    def test_rescore(self):
        f=b.DB/'dev/0_start'
        if not (f/'score.json').is_file():self.skipTest('run dev first')
        p=read(f/'prediction.json')
        rows=list(load_rows(f/'labels.gz'))
        s=scores8.score(p,rows)
        k=s['k10']
        self.assertEqual(s['hits'],read(f/'score.json')['hits'])
        for name in p['models']:
            rank=s['models'][name]['first'][:k]
            self.assertEqual(s['models'][name]['top'+str(k)]['mean'],
               sum(1 for row in rows if row['hits'] and row['hits'][0] in rank)/len(rows))
if __name__=='__main__':unittest.main()
