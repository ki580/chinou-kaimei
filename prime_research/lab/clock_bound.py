from scipy.special import ndtr,owens_t
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
def check(q=160, r=160, m=32, k=14, C=3.5,Y=1.5):
 cgrid=np.arange(-int(C*q),int(C*q)+1)/q
 ygrid=np.arange(-int(Y*r),int(Y*r)+1)/r
 x=ygrid[:,None]+cgrid
 times=np.arange(m+1)
 times=.75*times*(times+m*.2)/(1.2*m*m)
 convs=[]
 for dh in np.diff(times):
  sig=np.sqrt(dh)
  e=1/(1-1/(8*q*q*dh))
  R=int(8*q*sig)+1
  u=np.arange(-R,R+1)/(q*sig)
  mid=np.diff(ndtr(u))
  rb=(np.diff(-np.exp(-u*u/2)/np.sqrt(2*np.pi))*sig*q-mid*np.arange(-R,R))
  lb=mid-rb
  n=next_fast_len(len(cgrid)-1+2*R,real=True)
  def conv(l,r,fl=rfft(lb[::-1],n)*e,fr=rfft(rb[::-1],n)*e,R=R,n=n,e=e):
   # sum over cells centered at c of f(c+offset) w(offset)
   return np.minimum(1,e+irfft(rfft(l-1,n)*fl+rfft(r-1,n)*fr,n)[:,R-1:R-1+len(cgrid)])
  convs.append(conv)
 I0=int(Y*r)
 prev=ndtr(-ygrid)-2*owens_t(ygrid,np.sqrt(3))
 indexes=[np.clip(np.floor(x[:,:-1]*r/np.sqrt(1-h)+1e-10).astype(int)+I0,-1,2*I0) for h in times[1:]]
 print('q r m',q,r,m,flush=True)
 base=ndtr(2*(cgrid-ygrid[:,None]))
 for j in range(2,k+1):
  table=np.r_[prev,1]
  T=base
  for j0 in reversed(range(m)):
   A=table[indexes[j0]]
   if j0==m-1:
    L=R=np.minimum(A,T[:,1:])
   else:
    mask=A<.5*(T[:,:-1]+T[:,1:])
    L=np.where(mask,A,T[:,:-1])
    R=np.where(mask,A,T[:,1:])
   T=convs[j0](L,R)
  prev=np.minimum.accumulate(T[:,int(C*q)])
  print(j,1-prev[I0],prev[-1],flush=True)
if __name__=='__main__':
 import sys
 check(*map(int,sys.argv[1:]))
