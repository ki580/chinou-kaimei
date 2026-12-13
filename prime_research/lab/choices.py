from itertools import product
from functools import lru_cache
from math import factorial,log,prod
def nchoices(m,t,c,d):
    yield from walk(m,t,0,0,1,(),c,d)
def walk(m,t,i,j,k,a,c,d):
    if m<=t*i:
        yield a
    if not d:return
    k=max(k,(m-i*t-(d-1)*(m-1)*t+t-1)//t)
    for y in range(k,m):
        if j+y+1>c:break
        yield from walk(m,t,i+y,j+y+1,y,a+(y,),c,d-1)
def subs(a):
    if not a:
        yield (),()
        return
    k=a[0]
    j=a.count(k)
    for x,y in subs(a[j:]):
        for i in range(j+1):
            yield (k,)*i+x,(k,)*(j-i)+y

@lru_cache(None)
def mass(a):
    return 1. if not a else log(1+1/a[0])/a.count(a[0])*mass(a[1:])
def run(m,cap,degree):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import lsqr
    import numpy as np
    choices=list(nchoices(m,1,int(cap*m+1e-6),degree))
    index={():0}; r=[]; col=[]; e=[]
    for j,a in enumerate(choices):
        s=mass(a)**.5
        for b,c in subs(a):
            r.append(index.setdefault(b,len(index)))
            col.append(j)
            e.append(mass(b)**.5*mass(c)/s)
    M=coo_matrix((e,(r,col)),shape=(len(index),len(choices))).tocsr()
    v=np.zeros(len(index));v[0]=1
    sol=lsqr(M,v,atol=1e-9,btol=1e-9,iter_lim=200)
    u=sol[0]
    res=M@u
    print(m,cap,degree,len(choices),len(index),len(e),sol[2],res[0]**2/(res[1:]@res[1:]),flush=True)
    return {a:y/mass(a)**.5 for a,y in zip(choices,u)}
if __name__=='__main__':
    for m in [5,8,10,12,16,20,24]:
        for deg in [2,3,4,5,6]:
            if m>16 and deg>4:break
            run(m,2,deg)
