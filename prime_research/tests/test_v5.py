import math, unittest, tempfile
from pathlib import Path
from math import pi, gcd, cos
import numpy as np
import leading as f

def isp(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))
class Five(unittest.TestCase):
    def test_segments(self):
        for lo,length in [(1,100),(101,2000),(241**2,900),(3967921,100)]:
            p=f.small_primes(math.isqrt(lo+2*length))[1:]
            truth=np.array([isp(lo+2*i) for i in range(length)],int)
            for native in (False,True):
                np.testing.assert_array_equal(f.oddsegment(lo,length,p,native),truth)
    def test_block(self):
        cfg=f.schedule('dev',18,8,4)
        lo=cfg['obs'][0]
        B,H,h0=cfg['B'],cfg['H'],cfg['h0']
        c,a,r=f.block(lo,cfg,f.small_primes(math.isqrt(2*cfg['X']))[1:])
        self.assertLess(r,1e-8)
        xs=[x for x in range(lo,lo+B) if isp(x)]
        for j,v in enumerate([xs,[x for x in xs if isp(x-2)],
                                  [x for x in xs if any(isp(x-d) for d in range(1,9))]]):
            self.assertEqual(len(v),a[j])
            for i in range(H):
                self.assertEqual(sum(isp(x+h0-H+2*i) for x in v),c[j,i])
    def test_causality(self):
        for D,R in [(19,6),(22,9),(32,6)]:
            K=f.taps(D,R)
            for i,k in enumerate(K):
                d=2*i
                ideal=sum(sum(cos(2*pi*a*d/q) for a in range(q) if gcd(a,q)==1)*
                           math.sin(pi*(d/(q*D)-1))**8*128/(35*q*D)
                           for q in range(1,R+1) if q*D<d<2*q*D)
                self.assertAlmostEqual(k,ideal,places=12)
            obs=np.random.default_rng(1964).normal(size=(2,1024))
            y=f.forward(obs,K,512)
            for row in (0,1):
                z=[sum(K[l]*obs[row,j-l] for l in range(D//2+1,len(K))) for j in range(512,1024)]
                np.testing.assert_allclose(y[row],z,rtol=0,atol=1e-12)
            obs[:,1024-(D+1)//2:]=0
            np.testing.assert_allclose(f.forward(obs,K,512),y,rtol=0,atol=1e-12)
    def test_series(self):
        p=list(map(int,f.small_primes(101)))
        def truth(v):
            return math.prod((1-len({a%k for a in v})/k)/(1-1/k)**len(v) for k in p)
        for offsets in [(0,),(0,-2),(0,-2,-4),(0,-4,-6),(0,-2,-6,-8)]:
            a,b=f.series(offsets,4020,360,p)
            self.assertAlmostEqual(a,truth(offsets))
            for i in range(len(b)):
                self.assertAlmostEqual(b[i],truth(offsets+(4020+2*i,)),places=11)
    def test_different_blocks(self):
        from batch5 import DEV,EVAL
        for stage,g in [('dev',DEV),('eval',EVAL)]:
            for b,h,n in g:
                cfg=f.schedule(stage,b,h,n)
                seg=[]
                for loc in cfg['obs']+cfg['check']:
                    seg.append((loc-8,loc+cfg['B']))
                    seg.append((loc+cfg['h0']-cfg['H'],loc+cfg['h0']+cfg['H']+cfg['B']))
                seg.sort()
                self.assertEqual(len(seg),2*n)
                self.assertTrue(all(a[1]<=b[0] for a,b in zip(seg,seg[1:])))
if __name__=='__main__': unittest.main()
