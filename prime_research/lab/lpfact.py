import math,numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,hstack,identity
def part(n,U):
 if n==0:
  yield ()
 for i in range(min(n,U),0,-1):
  for p in part(n-i,i): yield (i,)+p
def w(p):
 return math.prod(p)*math.prod(math.factorial(p.count(x)) for x in set(p))
def subs(p):
 from itertools import product
 cs=list(sorted(set(p),reverse=True))
 for t in product(*(range(1+p.count(x)) for x in cs)):
  yield tuple(x for x,k in zip(cs,t) for _ in range(k)),math.prod(math.comb(p.count(x),k) for x,k in zip(cs,t))
def lp(n,D,k=3,show=False):
 lam=list(part(n,n))
 z=n/np.array([w(p) for p in lam])
 A={p:i for i,p in enumerate(p for j in range(D+1) for p in part(j,j))}
 r,c,v=zip(*((j,A[s],a) for j,p in enumerate(lam) for s,a in subs(p) if sum(s)<=D))
 h=coo_matrix((v,(r,c)),shape=(len(lam),len(A))).tocsr()
 E=identity(len(lam))
 res=linprog(np.r_[np.zeros(len(A)),z,z*(k-1)],A_eq=hstack([h,-E,E]),b_eq=np.zeros(len(lam)),bounds=[(1,1)]+[(None,None)]*(len(A)-1)+[(0,None)]*2*len(lam),method='highs')
 print(n,D,k,len(A),len(lam),res.fun,flush=True)
 if show:
  f=h@res.x[:len(A)]
  for j,p in enumerate(lam):
   if len(p)<=3 or abs(f[j])>1e-5 and z[j]*abs(f[j])>3e-3:print(p,round(f[j],5),round(z[j]*f[j],5))
 return res.fun
if __name__=='__main__':
 for n in range(7,26,2): lp(n,n//2)
