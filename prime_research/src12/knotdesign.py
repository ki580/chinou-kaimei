"""Numerical search that produced checks/tilt24.txt. Not used to validate it.
From prime_research, run with OPENBLAS_NUM_THREADS=1 and MKL_NUM_THREADS=1.
The optimizer can vary with BLAS and SciPy. Use the independent certificates
knotmean.py and knotprep.py + knotcheck.cpp for all proof values.
"""
from pathlib import Path
from math import factorial,ceil
from itertools import combinations
import numpy as np
import scipy.sparse as sp
from scipy.stats import qmc
from scipy.signal import fftconvolve
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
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

def F(k,t,r=.44,s=.025,b=.5,rho=None):
 return np.where(t<b,np.maximum(0,1-(t-s*k)/r),0)

def realPD(a,N,kmax=14,seed=23):
 for k in range(2,min(kmax,int(1/a))+1):
  if k*a>=1:break
  n=int(2**np.ceil(np.log2(N*min(1.,np.exp((4-k)*.92)))))
  # shifted simplex to avoid huge variance; factor 1/k! product
  e=qmc.Sobol(k-1,seed=seed)
  if k<6:
   t=e.random(n).T;w=np.ones(n)/n/factorial(k-1)
   rem=np.ones(n)
   for j in range(k-1):
    w0=np.log((rem-a*(k-1-j))/a)
    t[j]=a*np.exp(t[j]*w0)
    w*=w0;rem-=t[j]
   t=np.vstack([t,rem])
  else:
   z=e.random(n);z.sort(axis=1)
   t=np.diff(z,axis=1,prepend=0,append=1).T*(1-a*k)+a
   w=(1-a*k)**(k-1)/(n*factorial(k-1)*factorial(k))/np.prod(t,axis=0)
  yield k,t,w
def Dc(a,D=.625,b=12000,nmax=12,p=.125):
 # group by all >=p vs some <p
 y=round(a*b);assert abs(a*b-y)<1e-6
 t=np.arange(b+1)/b
 W=1./np.where(t>0,t*b,1)
 W[:y]=0;W[y]*=.5
 z=np.zeros(b+1);z[0]=1
 T=W.copy();yp=round(p*b);T[:yp]=0;T[yp]*=.5
 h=z.copy()
 u=np.maximum((D-t)/a,1e-4)
 pot=ss(np.minimum(u,15))/np.minimum(u,15)[:,None]/a;pot[u<1]=0
 for k in range(nmax+1):
  if k>0:
   z=fftconvolve(z,W)[:b+1]/k
   h=fftconvolve(h,T)[:b+1]/k
  g=pot[:,k%2]*(-1)**k
  yield k,t,g*h,g*(z-h)
def both(a=.045,n=80,N=65536,D=.625,limit=10,seed=23,cut=.125,extended=True,cap1=None,test=False,save='trial',f0=None,steps=[.004,.0002,.00001],split=True,fix=False):
 if not extended:cut=a+.0000001
 cap1=min(.5+a,D-a) if cap1==None else cap1
 cap0=.5 if not fix else cap1
 kmax=min(limit,ceil(cap1/a)-1)
 ids={(0,0,0):0}
 for k in range(1,kmax+1):
  for group in [0,1]:
   if not split and group==1:continue
   lo=int((cut if split and group==0 else a)*n*k+1e-10)
   cap=cap0 if split and group==0 else cap1
   for j in range(lo,ceil(cap*n)+1):ids[k,j,group]=len(ids)
 K=len(ids)
 v=np.zeros((kmax+1,n+2,2),int)
 for (k,j,g),i in ids.items():v[k,j,g]=i
 if not split:v[:,:,1]=v[:,:,0]
 def piece(k,t,group):
  c=np.flatnonzero((t<np.where(group,cap1,cap0)-1e-10)&(t>=a*k-1e-10))
  tt=t[c]*n
  j=(tt+1e-10).astype(int)
  idx=v[k,j,group[c]]
  good=idx>0
  return c[good],idx[good],tt[good]-j[good]
 dc=np.zeros(K)
 for k,t,w0,w1 in Dc(a,D,nmax=kmax,p=cut):
  if k==0:
   dc[0]=w0[0]
   continue
  for g,w in enumerate([w0,w1]):
   cap=cap1 if g else cap0
   # endpoint 1/2 weight at cap for k>=2
   i=int(round(cap*(len(t)-1)))
   w[i-1]+=w[i]*.5
   c,j,r=piece(k,t,np.full(len(t),g))
   dc+=np.bincount(j,w[c]*(1-r),minlength=K)
   dc+=np.bincount(j+1,w[c]*r,minlength=K)[:K]
 Z=[]
 W=[]
 x=np.zeros(len(ids))
 for (k,j,g),i in ids.items():x[i]=F(k,j/n,b=1.,r=.437,s=.033)
 x[0]=1.
 if f0!=None:x=np.load(f0)
 neg=0.
 for k,t,w in realPD(a,N,seed=seed):
  if w.sum()<1e-11:continue
  L=len(w)
  cols=[np.zeros(L,int)]
  rows=[np.arange(L)]
  vals=[np.ones(L)]
  y=np.ones(L)
  for i in range(1,min(k-1,kmax)+1):
   for vec in combinations(t,i):
    c,j,r=piece(i,sum(vec),(np.minimum.reduce(vec)<cut).astype(int))
    if test:y[c]+=(-1.)**i*(x[j]*(1-r)+x[j+1]*r)
    else:
     rows.extend([c,c]);cols.extend([j,j+1]);vals.extend([(-1.)**i*(1-r),(-1.)**i*r])
  if test:
   val=w@np.maximum(-y,0);neg+=val
   print('k',k,w.sum(),w@y,val)
  else:
   A=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(L,K))
   A.eliminate_zeros();W.append(w);Z.append(A)
 if test:print('valid',a,x@dc,neg,x@dc+3*neg,(1-neg)/(x@dc));return
 A=sp.vstack(Z,format='csr');del Z
 w=np.concatenate(W);del W
 print(a,A.shape,A.nnz,'trial',x@dc, x@dc+3*w@np.maximum(-A@x,0),flush=True)
 def fun(z,eps):
  x[1:]=z
  m=-(A@x)
  y=np.maximum(0,m)
  h=np.minimum(y,eps)
  return x@dc+3*w@(y-h+h*h*(.5/eps)),(dc-A.T@(h*w*(3/eps)))[1:]
 for eps in steps:
  opt=minimize(fun,x[1:].copy(),method='L-BFGS-B',jac=True,bounds=[(0,2)]*(len(ids)-1),args=(eps,),options={'maxiter':500,'ftol':1.e-9,'maxcor':30})
  x[1:]=opt.x
  neg=w@np.maximum(0,-A@x)
  np.save('lab/'+save,x)
  print(a,n,opt.nit,x@dc,neg,x@dc+3*neg,(1-neg)/(x@dc),flush=True)
 for k in range(1,min(limit,5)+1):
  for g in [0,1]:print(k,g,[round(float(x[i]),3) for (k1,j,g1),i in ids.items() if k1==k and g==g1],flush=True)
 return x,ids


if __name__=="__main__":
 # This decimal starting value creates a dummy endpoint at j=14 for group 1.
 # It does not contribute to either estimate. The true threshold is 1/24.
 Path("lab").mkdir(exist_ok=True)
 a=.0416666666666667
 x,ids=both(a,n=24,N=30000,save="knots")
 rows=[]
 for m in range(1,11):
  for g in [0,1]:
   start,end=(3-2*g)*m,12+g
   if start>=end:continue
   vals=[round(float(x[ids[m,j,g]])*1e5) for j in range(start,end+1)]
   rows.append(" ".join(str(j) for j in [m,g]+vals))
 candidate="\n".join(rows)+"\n"
 Path("lab/tilt24-candidate.txt").write_text(candidate,encoding="ascii")
 print("matches saved table",candidate.strip()==Path("checks/tilt24.txt").read_text().strip())
 both(a,n=24,N=500000,test=True,seed=451,f0="lab/knots.npy")
