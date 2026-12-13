"""Exact linear rational feasibility for the Heath-Brown case split in Ch. 237.
Run with z3-solver.  All assertions about real numbers are in QF_LRA."""
from itertools import combinations, product
from pathlib import Path
import json
import z3 as z
R = z.RealVal
def subsets(x):
    return [sum(y, R(0)) for m in range(len(x)+1) for y in combinations(x, m)]

def covered(m, hi='0.51612', cap='0.1448', extra=None):
    x, eps, t = z.Reals('x eps t')
    Z = 1-x-eps
    B = [z.Real('a'+str(j)) for j in range(m)]
    s = z.SolverFor('QF_LRA')
    s.add(x <= R(hi), x >= R('0.5'), eps > 0, eps <= R('0.00001'), t >= 0,
          sum(B)+t == 1, B[0] >= R(cap), B[-1] <= x)
    s.add(*[c <= d for c,d in zip(B,B[1:])])
    if extra is None:
        s.add(t <= 2*x-1+eps/4)
    else:
        extra(s, x, eps, t, B)
    for v in subsets(B):
        s.add(z.Or(v+t <= Z, v >= 1-Z))
    for a,b,c in combinations(B,3):
        u = 1-a-b-c
        s.add(z.Not(z.And(c+u < 2-3*x, c > 5*x/2+u-1, 7*x/2+2*u < 2)))
    for j, l in enumerate(B):
        for k in subsets([*B[:j],*B[j+1:],t]):
            s.add(z.Not(z.And(k>0, k+l>x, k+l<1, k<x, 3*k+x<l+1, k+2*x<l+1)))
    W = B+[t]
    for d in product(range(3),repeat=m+1):
        if len(set(d)) < 3:
            continue
        u = sum(k for a,k in zip(d,W) if a==1)
        v = sum(k for a,k in zip(d,W) if a==2)
        nu = u+v
        s.add(z.Not(z.And(u>0, v>0, u<R('.49'), v<R('.49'), nu>x, nu<R('.63'),
              z.Or(z.And(2*u+3*v<R('1.5'), 5*u+2*v<2, 4*u+3*v<2),
                   z.And(v<1-x, nu<R(153)/224-x/7, v+2*u<R(57)/64, v+4*u<R(57)/32-x)))))
    result = s.check()
    if result == z.sat:
        model = s.model()
        return {str(i):str(model.eval(i)) for i in [x,eps,t,*B]}
    if result != z.unsat:
        raise ArithmeticError(result)
    return 'unsat'

def run():
    data = {m:covered(m) for m in range(2,7)}
    print(data)
    assert all(i=='unsat' for i in data.values())
    witness = covered(3,hi='0.5162',cap='0.144')
    assert witness != 'unsat'
    print(witness)
    dest=Path(__file__).resolve().parents[1]/'checks'/'hb.json'
    dest.write_text(json.dumps(dict(coverage=data,control=witness),indent=1)+'\n')
if __name__=='__main__':
    run()
