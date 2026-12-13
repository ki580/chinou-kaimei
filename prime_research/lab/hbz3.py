import z3 as z
import itertools as it
import sys
def sub(x): return [sum(y, z.RealVal(0)) for m in range(len(x)+1) for y in it.combinations(x,m)]
def solve(m,X0='0.5177',cap=None,case=5,only=False):
 x=z.Real('x')
 if not cap: cap='0.143'
 L=z.RealVal(cap)
 Z=1-x-z.RealVal(1)/100000
 t=z.Real('t'); B=[z.Real('a'+str(j)) for j in range(m)]
 s=z.Solver(); s.add(x<=z.RealVal(X0),x>=.50001,t>=0,t<=2*x-1+z.RealVal(1)/1000000,sum(B)+t==1,B[0]>=L,B[-1]<=x)
 s.add(*[c<=d for c,d in zip(B,B[1:])])
 for v in sub(B):
  s.add(z.Or(v+t<=Z,v>=1-Z))
 if m>=3:
  for a,b,c in it.combinations(B,3):
   u=1-a-b-c
   s.add(z.Not(z.And(c+u<2-3*x,c>5*x/2+u-1,7*x/2+2*u<2)))
 if case>=1:
  for j,l in enumerate(B):
   for k in sub([*B[:j],*B[j+1:],t]):
    s.add(z.Not(z.And(k>0,k+l>x,k+l<1,k<x,3*k+x<l+1,k+2*x<l+1)))
 if case>=2:
  for d in it.product(range(3),repeat=m+1):
   W=B+[t]
   if len(set(d))<3:continue
   u=sum(k for a,k in zip(d,W) if a==1)
   v=sum(k for a,k in zip(d,W) if a==2)
   nu=u+v
   s.add(z.Not(z.And(u>0,v>0,u<.49,v<.49,nu>x,nu<.63,
         z.Or(z.And(2*u+3*v<1.5,5*u+2*v<2,4*u+3*v<2),
           z.And(case>=3, u<.5, v<1-x,z.RealVal('3')*v<1.5,
             v<.5,nu<z.RealVal(153)/224-x/7,
             v+2*u<z.RealVal(57)/64,v+4*u<z.RealVal(57)/32-x)))))
   if only and s.check()==z.unsat:break
 print(m, s.check(),flush=True)
 if s.check()==z.sat:
  def val(w): return float(s.model().eval(w).as_fraction())
  print([val(b) for b in B],val(t),val(x))
if __name__=='__main__':
 for m in range(2,7):solve(m,*sys.argv[1:3],case=int(sys.argv[3]) if len(sys.argv)>3 else 3)
