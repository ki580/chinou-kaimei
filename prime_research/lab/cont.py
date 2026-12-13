# Monte Carlo with importance sampling and integrated D; gap problem
import numpy as np
from scipy.signal import fftconvolve
from cap import ss
from math import factorial,log
from itertools import combinations
def Dk(a,D=.625,b=6000,nmax=12):
 y=round(a*b);t=np.arange(b+1)/b
 W=1./np.where(t>0,t*b,1)
 W[t<a]=0;W[y]*=.5
 z=np.zeros(b+1);z[0]=1
 u=np.maximum((D-t)/a,1e-4)
 pot=ss(u)/u[:,None]/a
 pot[u<1]=0
 for k in range(nmax+1):
  if k>0:z=fftconvolve(z,W)[:b+1]/k
  yield k,t,pot[:,k%2]*z*(-1)**k
def F(k,t,r=.44,s=.025,b=.5,rho=None):
 return np.where(t<b,np.maximum(0,1-(t-s*k)/r),0)
def PDs(a,N,kmax=12):
 rng=np.random.default_rng(20261213)
 for k in range(2,min(kmax,int(1/a))+1):
  n=int(N*min(1.,np.exp((4-k)*.9)))
  # size bias first (k-1) ordered; remaining at a.
  t=[];w=np.ones(n)/n/factorial(k-1)
  rem=np.ones(n)
  for j in range(k-1):
   w0=np.log((rem-a*(k-1-j))/a)
   ti=a*np.exp(rng.random(n)*w0)
   w*=w0
   t.append(ti);rem-=ti
  t.append(rem)
  yield k,np.array(t),w
def calc(a,F=F,N=100000):
 d=sum(F(k,t)@W for k,t,W in Dk(a))
 print('d',d)
 neg=0;mu=0
 for k,x,w in PDs(a,N):
  V=1.
  for i in range(1,k):
   for y in combinations(x,i):
    V+=(-1)**i*F(i,sum(y))
  v=np.maximum(-V,0)@w
  neg+=v;mu+=w@V
  print(k,w.sum(),v,w@V)
 print('total',d+3*neg,(1-neg)/d,'mu',mu+1)
if __name__=='__main__':calc(4/55)
