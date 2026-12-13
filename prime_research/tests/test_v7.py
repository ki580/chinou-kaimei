import math,random,unittest
import numpy as np
from core import sieve,primes_le,prime
import returns as r
from evaluate7 import score

def brute(h,end,z):
    buf=bytearray(b'\1')*(end+1)
    buf[0]=0
    for p in primes_le(z):
        for x in h:
            i=(-x)%p
            if i<=end: buf[i::p]=bytes(1+(end-i)//p)
    return np.flatnonzero(np.frombuffer(buf,dtype=np.uint8))
class Seven(unittest.TestCase):
    def test_small_and_boundaries(self):
        rng=random.Random(913537)
        for n in (0,1,2,62,63,64,65,127,128,129,255,256,257,769,2048,8192,59000,410000):
            for z in (2,3,19,167,379,2053):
                k=rng.randint(1,7)
                h=r.draw(rng,39,k,'A')[0]
                actual=r.candidates(h,n,z,cap=rng.randrange(2))
                np.testing.assert_array_equal(np.sort(actual),brute(h,n,z))
    def test_larger(self):
        for h in ([100000003,100000009],[100001,100003,100009,100013],[100001,100002]):
            for z in (53,1021):
                a=r.candidates(h,2345691,z)
                np.testing.assert_array_equal(np.sort(a),brute(h,2345691,z))
    def test_64bits(self):
        rng=random.Random(887)
        h=r.draw(rng,81,6,'A')[0]
        end=(1<<32)+1263510
        for z in (257,1021):
            a=r.candidates(h,end,z)
            self.assertEqual(len(a),len(set(a)))
            for start in [0,end//2,end-400000]:
                b=start+brute([x+start for x in h],400000,z)
                np.testing.assert_array_equal(np.sort(a[(a>start)&(a<=start+400000)]),b)
    def test_laws(self):
        for h in ([101,103,107,109],[101,103],[59],[10**19+17,10**19+21,10**19+23]):
            actual=r.forecast(35,h)
            for z in r.CUTS:
                expect=math.prod(math.log(x) for x in h)
                for p in primes_le(z):
                    m=sum(all((x+res)%p for x in h) for res in range(p)) if p<=101 else p-len({x%p for x in h})
                    expect*=(1-1/p)**len(h)*p/m
                self.assertTrue(math.isclose(expect,actual[f'z{z}'],rel_tol=1.e-11))
        self.assertRaises(ValueError,r.forecast,35,[3,4,5])
    def test_verification(self):
        for h in ([1000003],[1000003,1110137],[2222001,2222013,3333207]):
            row=dict(h=h,end=10331)
            expected=[t for t in range(1,row['end']+1) if all(prime(x+t) for x in h)]
            self.assertEqual(expected,r.check_row(row)['hits'])
    def test_sampling(self):
        for m in ('A','P'):
            for k in (1,2,5,7):
                trial=r.cohort('dev_test',48,k,6,m)
                for v in trial:
                    self.assertEqual(k,len(set(v['h'])))
                    self.assertTrue(all(2<<48<=x<3<<48 for x in v['h']))
                    if m=='P': self.assertTrue(all(prime(x) for x in v['h']))
                    for p in primes_le(k):self.assertLess(len({x%p for x in v['h']}),p)
    def test_censoring(self):
        f=[dict(H=dict(z4093=10.),D=13,end=40,p=dict(z4093=.55)) for _ in range(8)]
        c=[dict(hits=h,candidates=100,gmp=150,wheel_ns=1,verify_ns=1)
           for h in [[5,6],[10],[12],[13],[20],[21],[40],[]]]
        a=score(f,c)
        self.assertEqual(a['counts_mean'],[3/8,3/8,1/8,1/8])
        self.assertEqual(a['common_event'],4)
        self.assertEqual(a['cdf']['4.0']['n'],7)
        self.assertAlmostEqual(a['Brier']['z4093']['brier'],.2525)
        self.assertAlmostEqual(a['Brier']['fit_event']['brier'],.25)
