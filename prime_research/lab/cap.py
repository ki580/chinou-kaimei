import numpy as np
from collections import Counter
from math import factorial,prod,log
from itertools import product
from scipy.optimize import linprog
import scipy.sparse as sp
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from perm import parts,mass
def build():
 x=np.linspace(0,15,30001)
 s=np.zeros((2,len(x)))
 s[0,:]=2
 for _ in range(15):
  k=x>=1
  s[1,4000:]=.0005*cumulative_trapezoid(s[0,2000:-2000]/x[2000:-2000],initial=0)
  s[0,4000:]=2+.0005*cumulative_trapezoid(s[1,2000:-2000]/x[2000:-2000],initial=0)
 return CubicSpline(x,s.T)
ss=build()
def Fl(u):
 assert u>0
 return ss(min(15,u))/u
def lp(n,ys,D=.615,bcap=3,verbose=False,huge=False,method='highs',disc=True):
 # true cap 1 for prime, bcap else; maximize prime weight if <= bcap on rest
 y=min(ys)
 pts=list(parts(n,y))
 cap=np.array([mass(p)*n for p in pts])
 rr=[];cc=[];vv=[]
 patterns={}
 N=len(pts)
 for j,p in enumerate(pts):
  b=Counter(p)
  for counts in product(*(range(i+1) for i in b.values())):
   a=tuple(x for x,t in zip(b,counts) for _ in range(t))
   if sum(a)>=n*(D-.015 if huge else .5): continue
   for z in ys:
    if p[0]>=z:
     r=(z,a)
     i=patterns.setdefault(r,len(patterns))
     rr.append(i);cc.append(j);vv.append(prod(factorial(k)//factorial(t)//factorial(k-t) for k,t in zip(b.values(),counts)))
 A=sp.csr_matrix((vv,(rr,cc)),shape=(len(patterns),N))
 def get(z,a):
  t=sum(a)/n
  s=(z-.5*disc)/n
  return Fl((D-t)/s)*(mass(a)/s)
 U,L=np.array([get(z,a) for z,a in patterns]).T
 # ensure true avg feasible
 mu=A@cap
 U=np.maximum(U,mu)
 L=np.minimum(L,mu)
 c=np.zeros(N);c[-1]=-1
 bounds=[(0,bcap*v) for v in cap]
 bounds[-1]=(0,None)
 res=linprog(c,A_ub=sp.vstack((A,-A)),b_ub=np.r_[U,-L],bounds=bounds,method=method)
 if not res.success:print(res.message);return
 print(n,ys[:2],ys[-1],len(pts),len(patterns),-res.fun,flush=True)
 if verbose:
  K=len(patterns)
  coeff= -res.ineqlin.marginals[:K] + res.ineqlin.marginals[K:]
  u=A.T@coeff
  print('signs',sum(abs(coeff)>1e-6),'neg',-np.minimum(u,0)@cap,'prime',u[-1])
  print([(p,round(float(v),3)) for p,v in zip(patterns,coeff) if abs(v)>1e-6][:80])
  print('bad',[(p,round(float(v),3)) for p,v in zip(pts,u) if v<-1e-6][:20])
if __name__=='__main__':
 for n in [70,90,110]:
  for a in [.185,.145,.125,.10,.09]:lp(n,[round(a*n+.5)])
