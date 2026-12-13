import math,unittest,tempfile
from pathlib import Path
import numpy as np
import leading as l
import mirrors as m
import carrier as c
import linear as u
from core import prime,primes_le

class Six(unittest.TestCase):
    def test_mirror_pairs(self):
        widths=[128,384,768,4096]
        for x,d,M in [(16381,2048,62),(123456791,110,64),(10**13+37,10**9,20)]:
            p=l.small_primes(math.isqrt(x+d+max(widths)))[1:]
            a=m.encode(x,d,widths,M,p,native=False)
            b=m.encode(x,d,widths,M,p,native=True)
            np.testing.assert_array_equal(a,b)
            for j in (1,2,3,12,13,M-1,M):
                for i,w in enumerate(widths):
                    self.assertEqual(sum(prime(x-j-t) and prime(x-j+t) for t in range(d,d+w)),a[i,j-1])
    def test_crt(self):
        x=2**36+317
        ps=primes_le(73)
        obs=[(p,(x+(p in (11,17,41)))%p) for p in ps]
        r,M=m.join_crt(obs)
        self.assertEqual(m.correct(r,M,1<<36),x)
        self.assertIsNone(m.correct(4,19,100))
        self.assertTrue(all(r%p==y for p,y in obs))
    def test_list(self):
        b=53
        X=1<<b
        z=5*X//4+1
        while not prime(z):z+=2
        ss={p:-(np.arange(p)-z%p)**2 for p,w,r,a in m.shape(b,128)}
        xs=m.list_crt(ss,X,128)
        self.assertEqual(int(xs[0]),z)
        self.assertTrue(all(5*X//4<=int(x)<7*X//4 and x%2 for x in xs))
    def test_covariance(self):
        ps=primes_le(11)[1:]
        period=math.prod(ps)
        j=np.arange(period)
        f=np.full(period,2.)
        for p in ps:
            f*=1-1/(p-1)**2
            f[j%p==0]*=(p-1)/(p-2)
        for y,(mean,g) in zip((f,np.log(f)),u.covariance(10,11)):
            self.assertAlmostEqual(y.mean(),mean)
            for k,v in enumerate(g):
                self.assertAlmostEqual(np.mean((np.roll(y,k)-mean)*(y-mean)),v)
    def test_filters(self):
        g=u.covariance(96)[0][1]
        for v in (0.,.001):
            k,d=u.fit(g,96,v)
            idx=np.arange(96)
            C=g[abs(idx[:,None]-idx[None,:])]+v*np.eye(96)
            np.testing.assert_allclose(k,np.linalg.solve(C,g[1:]),atol=1e-11)
            self.assertAlmostEqual(d['mse'],g[0]-2*g[1:]@k+k@C@k)
            x=np.random.default_rng(976).normal(2,.1,1024)
            for log in (False,True):
                mean=math.log(2) if log else 2.
                t=u.predict(x,k,mean,log)
                for j in (96,97,128,512,570,900,1023):
                    vals=x[j-96:j][::-1]
                    if log:vals=np.log(vals)
                    y=mean+(vals-mean)@k
                    self.assertAlmostEqual(t[j],math.exp(min(math.log(100),y)) if log else y)
    def test_odd(self):
        D,R=19,9
        K=u.odd_taps(D,R)
        for i,k in enumerate(K):
            d=2*i
            ideal=sum(sum(math.cos(2*math.pi*a*d/q) for a in range(q) if math.gcd(a,q)==1)*
                      math.sin(math.pi*(d/(q*D)-1))**8*256/(35*q*D)
                      for q in range(1,R+1,2) if l.mu_table(q)[q] and q*D<d<2*q*D)
            self.assertAlmostEqual(k,ideal,places=12)
    def test_collect(self):
        f=l.schedule('tiny_v6',18,8,4)
        H=f['H']
        for mode in ('obs','check'):
            with tempfile.TemporaryDirectory() as loc:
                y,n=c.collect(f,mode,Path(loc))
                p=l.small_primes(math.isqrt(2*f['X']))[1:]
                allc=sum(l.block(t,f,p)[0][0] for t in f[mode])
                if mode=='obs':allc[-1]=0
                else:allc=allc[H//2:]
                np.testing.assert_array_equal(np.rint(y*n),allc)
if __name__=='__main__':unittest.main()
