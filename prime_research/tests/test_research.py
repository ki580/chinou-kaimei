import unittest as ut
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from core import *
from random import Random
from math import isqrt
import masks,gaps,forward,channels,independent,phases,queries,lattice,plan
from flint import fmpz

def simple(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))

class Mathematics(ut.TestCase):
    def setUp(self):
        self.rg=Random(4917473)
    def test_prime(self):
        for i in range(-1,25000): self.assertEqual(prime(i),simple(i))
        for n in (2047,1373653,25326001,3215031751,2152302898747,3825123056546413051,
                  341550071728321,318665857834031151167461,(1<<127)+1,
                  (1<<127)-1,(1<<89)-1,(1<<61)-1,(1<<64)-59):
            self.assertEqual(prime(n),bool(fmpz(n).is_prime()))
        self.assertFalse(prime(318665857834031151167461))
    def test_sieve(self):
        P=primes_le(2000)
        self.assertEqual(P,tuple(i for i in range(2001) if simple(i)))
        self.assertEqual(sieve(2,0,P),b'')
        with self.assertRaises(ValueError): sieve(1,4,P)
        for start in (2,3,21,73,100,1000,3001):
            for z in (1,2,3,7,40,97,1000):
                for size in (0,7,129):
                    A=sieve(start,size,primes_le(z))
                    self.assertEqual(A,bytes(all(i==p or i%p!=0 for p in primes_le(z))
                                            for i in range(start,start+size)))
                    self.assertEqual(prime_flags(start,size,z),bytes(map(simple,range(start,start+size))))
    def test_event_world(self):
        births,intensity=phases.pulse_world(20000)
        self.assertEqual(tuple(births),primes_le(20000))
        for t in range(2,20001):
            self.assertEqual(intensity[t],sum(t%p==0 for p in primes_le(isqrt(t))))
    def test_future_and_past(self):
        P=primes_le(105000)
        for _ in range(45):
            i=self.rg.randrange(100,9000)
            x=P[i]
            for k in (1,3,11,35):
                c=gaps.consecutive(x,k)
                self.assertEqual(history_offsets(c),[x-P[i-j] for j in range(k+1)])
                self.assertEqual(next_exact(x,k),tuple(p-x for p in P[i+1:i+1+k]))
            self.assertIsNone(next_exact(x,3,cap=P[i+3]-x-1))
            self.assertEqual(next_exact(x,0),())
        with self.assertRaises(ValueError): history_offsets([2,-2])
    def test_threshold(self):
        for _ in range(100):
            X=1<<self.rg.choice([12,14,16,18])
            x=X+self.rg.randrange(X)
            z=self.rg.randrange(17,120)
            s=past_offsets(x,1000,z)
            P=primes_le(z)
            expected=None
            for n in range(1,len(s)+1):
                t=singletons(s[:n],z)
                if t.modulus>=X:
                    expected=(n,s[n-1])
                    break
            for u in (singleton_threshold(s,z,X),masks.threshold(s,z,X,log(X))):
                self.assertEqual(expected,u[:2] if u else None)
                if u: self.assertEqual(u[2].unique(X,2*X),x)
            self.assertEqual(masks.bits_to_offsets(masks.deltas(s)),s)
            mask=phases.phase_mask(1000,P,[x%p for p in P])
            self.assertEqual(s,[j for j,v in enumerate(mask,1) if v])
    def test_crt_and_lattice(self):
        for _ in range(150):
            lo=self.rg.randrange(511,1800)
            hi=lo+self.rg.randrange(1,1200)
            y=self.rg.randrange(lo,hi)
            U={}
            for p in primes_le(self.rg.randint(3,47)):
                U[p]=tuple(sorted({y%p}|{self.rg.randrange(p) for i in range(self.rg.randrange(4))}))
            truth=[x for x in range(lo,hi) if all(x%p in A for p,A in U.items())]
            self.assertEqual(crt_list(lo,hi,U),truth)
            self.assertEqual(sorted(independent.solution_stream(lo,hi,U,wheel=20)),truth)
            a,cert=lattice.recover(lo,hi,U,max_dim=8)
            if a is not None: self.assertEqual(a,truth)
        self.assertEqual(crt_list(10,15,{}),list(range(10,15)))
        self.assertEqual(crt_list(10,15,{3:()}),[])
    def test_lattice_witness(self):
        d=lattice.two_roots_demo()
        self.assertEqual(d['recovered'],d['planted'])
        self.assertIsNone(d['branch_cap_200000'])
        c=d['cert']
        verify=lambda a:lattice.verify_certificate(a,d['constraints'],d['lo'],d['hi'])
        self.assertTrue(verify(c))
        for key,val in (('radius',0),('radius',-1),('coeff',[1]),('coeff',[0]),
                        ('primes',[]),('step',2),('origin',0)):
            self.assertFalse(verify(dict(c,**{key:val})))
        U={3:(1,2),5:(0,1,2),7:(0,1)}
        rows,N,powers=lattice.basis(7,39,U)
        M=fmpz_mat_from(rows)
        self.assertEqual(int(M.det()),39**21*3**2*5**3*7**2)
        for p,A in U.items():
            for a in A:
                for row in rows:
                    self.assertEqual(sum(c//powers[i]*a**i for i,c in enumerate(row))%p,0)
    def test_gaps(self):
        lo,hi,z=1<<14,1<<15,61
        P=primes_le(hi+900)
        for _ in range(30):
            i=self.rg.randrange(P.index(next(p for p in P if p>=lo)),P.index(next(p for p in P if p>=hi)))
            x=P[i]
            k=self.rg.randrange(1,19)
            c=gaps.consecutive(x,k)
            offsets=history_offsets(c)
            truth=[j for j,y in enumerate(P) if lo<=y<hi and [y-P[j-l] for l in range(k+1)]==offsets]
            a=predict_gaps(lo,hi,c,z,3)
            self.assertEqual(a["origins"],[P[j] for j in truth])
            futures={tuple(P[j+t]-P[j] for t in (1,2,3)) for j in truth}
            self.assertEqual(a["forecast"],next(iter(futures)) if len(futures)==1 else None)
        with self.assertRaises(ValueError): predict_gaps(lo,hi,[1,1])
    def test_independent(self):
        X=256
        P=[p for p in primes_le(3*X) if 2*X<=p<3*X]
        z=23
        for _ in range(15):
            x=4*X+self.rg.randrange(X)
            S=[x-self.rg.choice(P) for i in range(25)]
            for mode in ('prime','rough'):
                def eligible(y,v):
                    if mode=='prime': return all(y-t in P for t in v)
                    return all((y-t)%p for p in primes_le(z) for t in v)
                t=None
                for k in range(1,len(S)+1):
                    a=[y for y in range(4*X,5*X) if eligible(y,S[:k])]
                    self.assertEqual(independent.solve(S[:k],X,z,mode,limit=None),a)
                    if len(a)==1:
                        t=k
                        break
                b=independent.unique_threshold(S,X,z,mode,9)
                self.assertEqual(t,b[0] if b else None)
    def test_channels(self):
        for _ in range(30):
            X=1<<16
            x=X+self.rg.randrange(X)
            z=160
            f=channels.factor_stream(x,200,z)
            self.assertEqual(f,[[p for p in primes_le(z) if (x-j)%p==0] for j in range(1,201)])
            for r in channels.LEVELS:
                a=channels.channel_reader(f,X,X,r)
                if a:
                    h,y,w,k=a
                    self.assertEqual(y,x)
                    self.assertIsNone(channels.channel_reader(f[:h-1],X,X,r))
                    self.assertGreaterEqual(prod({p for t in f[:h] for p in t[:r or None]}),X)
    def test_oracle(self):
        b=16
        par=queries.question(b)
        for x in gaps.sample_primes(1<<b,1<<b,100,self.rg):
            obs=queries.observation(x,par)
            g=next_exact(x)[0]
            for which in (False,True):
                f,j,c=queries.query_policy(obs,par,lambda h:simple(x+h),which)
                self.assertEqual(j,g)
                expected=[i for i in range(1,g+1) if all((x+i)%p for p in
                    primes_le(par['z0'] if which and i<=par['H0'] else par['w0']))]
                self.assertEqual((expected[0],len(expected)),(f,c))
    def test_forward(self):
        par=plan.params(18)
        X=1<<18
        xs=[X+self.rg.randrange(X) for _ in range(200)]
        for x,(past,bits),flags in zip(xs,forward.inputs(xs,par),forward.truth(xs,par),strict=True):
            self.assertEqual(list(forward.positions(bits)),future_candidates(x,par['H'],par['z']))
            self.assertEqual(list(forward.positions(past)),past_offsets(x+1,par['H'],par['z']))
            self.assertEqual(list(forward.positions(flags)),future_exact(x,par['H']))
    def test_counterexamples(self):
        p=plan.read(plan.DATA/'witnesses.json')
        for d,entry in p['gaps']['common_future'].items():
            for x,f in entry['verified_by_full_interval']:
                self.assertEqual(gaps.consecutive(x,len(entry['gaps'])),entry['gaps'])
                self.assertEqual(list(next_exact(x,3)),f)
        m=p["binary"]
        for x,g in m["ambiguous"]["truth"]:
            self.assertEqual(g,next_exact(x)[0])
            self.assertEqual(future_candidates(x,m["H"],m["z"]),m['ambiguous']['survivors'])
            self.assertEqual(past_offsets(x,m["H"],m["z"]),m['ambiguous']['past'])
        a=m['first_wrong']
        self.assertEqual(prod(a['factors']),a['x']+a['survivors'][0])
        self.assertNotEqual(a['g'],a['survivors'][0])

def fmpz_mat_from(a):
    from flint import fmpz_mat
    return fmpz_mat(a)

if __name__=='__main__': ut.main()
