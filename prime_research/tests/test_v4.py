"""Check the law probes by direct small-integer enumeration and exact products."""
from pathlib import Path
import sys,unittest
from math import isqrt,exp,log,prod
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/p) for p in ('src','src3','src4')]
import ranks as r
import batch4 as b4

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))
class Rank(unittest.TestCase):
    def test_schedule(self):
        obj=b4.spec()
        self.assertEqual(len(obj['eval']),8)
        if (b4.DB/'freeze.json').exists(): b4.check()
    def test_ranks(self):
        for name in b4.names:
            b=22
            cfg=r.config(b,name)
            M=cfg['M']
            lam=cfg['lam']
            for xs,Js in r.blocks(cfg,b,10,'unit',name):
                for x in xs:
                    if cfg['who']=='prime': self.assertTrue(prime(x))
                    self.assertEqual(x%2,1)
                    for J in Js:
                        self.assertEqual(len(set(J)),cfg['w'])
                        I=list(range(1,cfg['u']+1))+J
                        self.assertEqual(I,sorted(set(I)))
                        ds=[sum(((i>>p)&1)<<j for p,j in enumerate(I)) for i in range(M)]
                        vals=[x^d if cfg['kind']=='xor' else x+d for d in ds]
                        self.assertEqual(vals,list(r.candidates(x,J,cfg['kind'],cfg['u'])))
                        self.assertEqual(len(set(vals)),M)
                        self.assertTrue(all((1<<b)<=y<(3<<b) and y%2==1 for y in vals))
                        hits=[i for i,y in enumerate(vals) if i and prime(y)]
                        self.assertEqual(hits,r.labels(x,J,cfg))
                        p=r.forecast(x,J,cfg)
                        self.assertAlmostEqual(p[0],exp(-lam))
                        self.assertAlmostEqual(p[1],prod(1-2/log(y) for y in vals[1:]))
                        free=[y for y in vals[1:] if all(y%d for d in range(2,44))]
                        self.assertEqual(len(free),p[3])
                        self.assertAlmostEqual(p[2],prod(1-1/(r.V*log(y)) for y in free))
                        m=r.measurements(p,hits,M,lam)
                        self.assertEqual(m['first_half'],not any(prime(y) for y in vals[1:M//2]))
                        self.assertEqual(m['AB'],sum(i<M//2<=j for i in hits for j in hits))
                        self.assertEqual(m['empty'],not hits)
    def test_histograms(self):
        for name in b4.names:
            f=b4.folder_for('dev',name,30)
            if not (f/'score.json').exists(): continue
            info=b4.read(f/'score.json')
            self.assertEqual(info, r.score(f,r.config(30,name)))
            self.assertEqual(sum(info['counts'].values()),4*info['n_groups'])
            self.assertAlmostEqual(info['summary']['mean']['empty'],info['counts'].get('0',0)/info['n'])
if __name__=='__main__': unittest.main()
