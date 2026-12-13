from cont import *
import scipy.sparse as sp
from scipy.optimize import minimize
def build(a,n=100,N=50000,cap=.5,D=.625,limit=8,seed=1234):
 kmax=min(limit,int(cap/a))
 y=int(a*n)
 l=int(cap*n)
 ids={(0,0):0}
 for k in range(1,kmax+1):
  for j in range(int(a*n*k-1e-10),l+1):ids[k,j]=len(ids)
 K=len(ids)
 v=np.zeros((kmax+1,l+2),int)
 for (k,j),i in ids.items():v[k,j]=i
 def piece(k,t):
  c=np.flatnonzero(t<cap-1e-9)
  tt=t[c]*n
  j=tt.astype(int)
  return c,v[k,j],tt-j
 dc=np.zeros(K)
 for k,t,w in Dk(a,D,nmax=kmax):
  c,i,r=piece(k,t)
  dc+=np.bincount(i,w[c]*(1-r),minlength=K)
  dc+=np.bincount(i+1,w[c]*r,minlength=K)[:K]
 Z=[sp.csr_matrix(([1.],([0],[0])),shape=(1,K))]
 W=[np.array([0.])]
 for k,x,w in PDs(a,N):
  if sum(w)<1e-9:continue
  L=len(w)
  cols=[np.zeros(L,int)]
  rows=[np.arange(L)]
  vals=[np.ones(L)]
  for i in range(1,min(k-1,kmax)+1):
   for y in combinations(x,i):
    c,j,r=piece(i,sum(y))
    rows.extend([c,c]);cols.extend([j,j+1]);vals.extend([(-1.)**i*(1-r),(-1.)**i*r])
  A=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(L,K+1))[:,:K]
  A.eliminate_zeros()
  W.append(w);Z.append(A)
 return dc,sp.vstack(Z,format='csr'),np.concatenate(W),ids
def solve(a=.07,n=60,N=20000,cap=.5,D=.625,limit=8):
 d,A,w,ids=build(a,n,N,cap,D,limit)
 print(A.shape,A.nnz,flush=True)
 x=np.zeros(len(ids))
 for (k,j),i in ids.items():x[i]=F(k,j/n,b=1.)
 x[0]=1.
 def fun(z,eps):
  x[1:]=z
  m=-(A@x)
  y=np.maximum(0,m)
  h=np.minimum(y,eps)
  return x@d+3*w@(y-h+h*h*(.5/eps)),(d-A.T@(h*w*(3/eps)))[1:]
 for eps in [.005,.0005,.00005]:
  opt=minimize(fun,x[1:].copy(),method='L-BFGS-B',jac=True,bounds=[(0,2)]*(len(ids)-1),args=(eps,),options={'maxiter':500,'ftol':2.e-9,'maxcor':40})
  x[1:]=opt.x
  neg=w@np.maximum(0,-A@x)
  print(a,n,opt.nit,x@d,neg,x@d+3*neg,(1-neg)/(x@d),flush=True)
 for k in range(1,min(limit,5)+1):print(k,[round(float(x[i]),3) for (k1,j),i in ids.items() if k1==k],flush=True)
 return x,d,A,w,ids
if __name__=='__main__':
 for a in [.07,.09,.05,.06]:
  solve(a)
