from perm import *
def exact(n,d=.625,verbose=False):
 pats=[p for a in range(int(n*d+1e-5)+1) for p in parts(a)]
 pind={p:i for i,p in enumerate(pats)}
 pts=list(parts(n))
 cap=np.array([mass(p)*n for p in pts])
 rr=[];cc=[];vv=[]
 for i,A in enumerate(pats):
  pass
 ti={p:i for i,p in enumerate(pts)}
 for i,A in enumerate(pats):
  for B in parts(n-sum(A)):
   j=ti[tuple(sorted(A+B))]
   rr.append(i);cc.append(j);vv.append(mass(B))
 W=sp.csr_matrix((vv,(rr,cc)),shape=(len(pats),len(pts)))
 print('built',n,W.shape,W.nnz,flush=True)
 c=np.zeros(len(pts));c[-1]=-1
 bounds=[(0,3)]*len(pts);bounds[-1]=(1,5)
 res=linprog(c,A_eq=W,b_eq=np.ones(len(pats)),bounds=bounds,method='highs-ipm')
 if not res.success: print(res.message);return
 print(n,d,-res.fun)
 coeff=-res.eqlin.marginals/(n*np.array([mass(p) for p in pats]))
 u=(W.T@(-res.eqlin.marginals))/cap
 print('neg',-np.minimum(u,0)@cap,'prime',u[-1])
 if verbose:
  print([(p,round(v,4)) for p,v in zip(pats,coeff) if abs(v)>1e-5 and mass(p)>1e-5][:140])
  for k in range(1,6):print(k,[(p,round(v,3)) for p,v in zip(pts,res.x) if len(p)==k and v>.01][:30])
if __name__=='__main__':
 for n in [16,19,21,24,26,28,29,30,32,34]:exact(n,verbose=n==24)
