import lpfact as z
from scipy.optimize import linprog
import numpy as np
from scipy.sparse import coo_matrix,hstack
def opt(n,D,k=2.5,packing=.125,show=False,bits=None,ignore=1e-9):
 def ok(p):
  if sum(p)>D:return False
  if not p or packing is None:return True
  if p[0]>n/2:return False
  return any(n/2>=sum(p)-sum(t) and sum(t)<=n*packing for t,m in z.subs(p[::-1]))
 lam=[p for p in z.part(n,n) if n/z.w(p)>ignore]
 A0={p:i for i,p in enumerate(p for j in range(D+1) for p in z.part(j,j) if ok(p))}
 r=[];c=[];v=[]
 for j,p in enumerate(lam):
  for s,b in z.subs(p):
   i=A0.get(s,None)
   if i is not None:r.append(j);c.append(i);v.append(b)
 p=np.array([n/z.w(x) for x in lam])
 A=coo_matrix((v,(r,c)),shape=(len(lam),len(A0))).tocsc()
 res=linprog(-np.eye(1,A.shape[0])[0],A_eq=A.T,b_eq=A.T@p,bounds=[(0.,None)]+[(0.,k*u) for u in p[1:]],method='highs')
 print(n,D,packing,k,len(A0),len(lam),None if res.fun is None else -res.fun,flush=True)
 if show:
  for a,e in sorted(zip(A0,-res.eqlin.marginals),key=lambda t:(len(t[0]),t[0])): 
   if len(a)<=3:print(a,round(e,5))
  print('config')
  f=A@(-res.eqlin.marginals)
  for y,g,j,x in zip(lam,f,p,res.x):
   if len(y)<=3 or abs(g)*j>.005:print(y,round(g,4),round(g*j,4),round(x/j,4))
if __name__=='__main__':
 for n in (16,20,22,24,26,29,32):
  for packing in [.125,None]:
   opt(n,int(n*.625),packing=packing)
