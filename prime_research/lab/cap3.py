from cap import *
from functools import lru_cache
from math import comb
from scipy.integrate import quad
defpts=parts
def configs(n,y):
 for p in parts(n,y):
  if len(p)==1:yield p
 for i in range(1,n//y+1):
  for p in parts(n-i,y):
   if len(p)>i:yield p
@lru_cache(None)
def ir(k,l):
 return sum((-1)**j * comb(k,j) * (l-j)**(k-1) for j in range(l))/factorial(k-1)
def simplecap(n,p,upper=False):
 k=len(p)
 if k==1:return 1
 l=n-sum(p)
 x=l/k
 dev=sum(1/(j+x)**2 for j in p)
 if upper:
  fac=1
  for j in p:
   pass
  # use endpoint later
 else:fac=1+.075*dev
 return ir(k,l)*n/prod((j+x)**b *factorial(b) for j,b in Counter(p).items())*fac
@lru_cache(None)
def cases(p):
 b=Counter(p)
 z=[]
 for counts in product(*(range(i+1) for i in b.values())):
  a=tuple(x for x,t in zip(b,counts) for _ in range(t))
  z.append((a,prod(comb(k,t) for k,t in zip(b.values(),counts))))
 return z
def pieces(n,y,ap,d=.625):
 x,w=np.polynomial.legendre.leggauss(4)
 x=(x+1)/2;w=w/2
 @lru_cache(None)
 def ff(k,t):
  z=np.arange(4**k)
  v=np.array([x[(z//4**i)%4] for i in range(k)])
  u=(d*n-t-v.sum(axis=0))/y
  wt=np.asarray([w[(z//4**i)%4] for i in range(k)]).prod(axis=0)
  return np.atleast_1d(wt)[:,None]*ss(u)/np.asarray(u).reshape(-1,1)*n/y,v
 def calc(a):
  if not a:return Fl(d*n/y)*n/y
  b=Counter(a)
  m=mass(a)
  if len(a)>6: return m*prod(j*log(1+1/j) for j in a)*Fl((d*n-sum(a)-len(a)/2)/y)*n/y
  base,v=ff(len(a),sum(a))
  return (base/np.prod(np.asarray(a)[:,None]+v,axis=0)[:,None]).sum(axis=0)/prod(factorial(b[j]) for j in b)
 return np.array([calc(a) for a in ap]).T
def lp(n,y,d=.625,bcap=3.08,verbose=False,huge=False,method='highs-ds',disc=True,maxk=10):
 pts=list(configs(n,y))
 cap=np.array([simplecap(n,p) for p in pts])
 rr=[];cc=[];vv=[]
 ap={}
 N=len(pts)
 for j,p in enumerate(pts):
  for a,v in cases.__wrapped__(p):
   if len(a)>maxk or sum(a)+len(a)>=n*(d-.015 if huge else .5): continue
   i=ap.setdefault(a,len(ap))
   rr.append(i);cc.append(j);vv.append(v)
 A=sp.csr_matrix((vv,(rr,cc)),shape=(len(ap),N))
 K=len(ap)
 U,L=pieces(n,y,ap,d)
 c=np.zeros(N);c[0]=-1
 bounds=[(0,bcap*v) for v in cap]
 bounds[0]=(0,None)
 print('start',n,y,N,K,flush=True)
 res=linprog(c,A_ub=sp.vstack((A,-A)),b_ub=np.r_[U,-L],bounds=bounds,method=method)
 if not res.success:print(res.message);return
 coeff= -res.ineqlin.marginals[:K] + res.ineqlin.marginals[K:]
 u=A.T@coeff;neg=-np.minimum(u,0)@cap
 print(n,y,N,K,-res.fun,neg,(1-neg)/(-res.fun-bcap*neg),'active',sum(abs(coeff)>1e-7),flush=True)
 if verbose:
  print([(p,round(float(v),3)) for p,v in zip(ap,coeff) if abs(v)>1e-6][:48])
 return [(p,float(v)) for p,v in zip(ap,coeff) if abs(v)>1e-6]
if __name__=='__main__':
 for n,y in [(50,6),(45,5),(40,4),(50,5),(60,6),(65,7),(70,7)]:lp(n,y,verbose=n==45)
