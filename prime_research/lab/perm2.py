import numpy as np
from collections import Counter
from math import factorial,prod
from itertools import product
from scipy.optimize import linprog
import scipy.sparse as sp
def parts(n,m=1):
 if not n:
  yield ()
  return
 for i in range(m,n+1):
  for p in parts(n-i,i):
   yield (i,)+p
def mass(a):
 return 1./prod(k**v * factorial(v) for k,v in Counter(a).items())
def solve(n,alpha=.5,y=1,verbose=False):
 # full available sums with no small factors if y>1
 pats=[p for a in range(int(n*alpha+1e-5)+1) for p in parts(a,y) if allowed(p,n)]
 pind={p:i for i,p in enumerate(pats)}
 pts=list(parts(n,y))
 cap=np.array([mass(p)*n for p in pts])
 rr=[];cc=[];vv=[]
 for j,p in enumerate(pts):
  b=Counter(p)
  for counts in product(*(range(i+1) for i in b.values())):
   a=tuple(x for x,t in zip(b,counts) for _ in range(t))
   i=pind.get(a)
   if i is not None:
    rr.append(i);cc.append(j);vv.append(prod(factorial(k)//factorial(t)//factorial(k-t) for k,t in zip(b.values(),counts)))
 A=sp.csr_matrix((vv,(rr,cc)),shape=(len(pats),len(pts)))
 mu=A@cap
 from time import time
 t0=time()
 b=np.zeros(len(pats));b[0]=0
 c=np.zeros(len(pts)+1);c[-1]=1
 bounds=[(0,v) for v in cap]+[(0,1)]
 assert pts[-1]==(n,)
 bounds[-2]=(1,1)
 res=linprog(c,A_eq=sp.hstack((A,-mu[:,None])),b_eq=b,bounds=bounds,method='highs-ipm')
 if not res.success: print(res);return
 print(n,alpha,y,len(pts),len(pats),res.fun,1/res.fun,'in',time()-t0,flush=True)
 if verbose:
  coeff=-res.eqlin.marginals
  D=coeff@mu
  u=(A.T@coeff);um=-np.minimum(u,0)@cap
  print('Uprime,D,neg',u[-1],D,um)
  print('nonzero',sum(abs(coeff)>1e-6))
  print('lambda',[(p,round(v/u[-1],3)) for p,v in zip(pats,coeff) if abs(v)>1e-6][:100])
  print('minus',[(p,round(v/u[-1],3)) for p,v in zip(pts,u) if v<-1e-6][:20])
  for k in range(1,7):
   print(k,'frac',[(p,round(z/w,3)) for p,z,w in zip(pts,res.x,cap) if len(p)==k][:30])
if __name__=='__main__':
 import sys
 for n in map(int,sys.argv[1:]):
  solve(abs(n),verbose=n<0)

