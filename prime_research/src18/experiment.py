"""V23 exact experiments with blinded predictions and a d=2 passive comparator."""
from plan import randgen
from slots import schedule,moduli
from meter import measure
from geometry import certificate,dot
from math import gcd,prod,log,ceil
from flint import fmpz
from time import process_time,perf_counter
import gmpy2

def prime(n):
    return bool(gmpy2.is_prime(n) and fmpz(n).is_prime())

def nextgap(x):
    a=gmpy2.mpz(x)
    while True:
        a=gmpy2.next_prime(a)
        if fmpz(int(a)).is_prime():return int(a)-x

def hidden(stage,b,logB,d,i):
    rng=randgen(stage,'23/input',f'{b}/{logB}/{d}',i)
    X=1<<b;B=1<<logB
    x=rng.randrange(X,2*X)
    while True:
        a=[rng.randint(1,B) for _ in range(d)]
        if i%4==1:a=[1]+[B]*(d-1)
        if i%4==2:a=[B-1]*((d+1)//2)+[B]*(d//2)
        if i%4==3:a=[B]+[2**k for k in range(d-2)]+[1]
        if 2*max(a)>=B and gcd(*a)==1:break
    return x,tuple(a)

def oracle(x,a,T):
    calls=0
    def query(u):
        nonlocal calls
        calls+=1
        assert 1<=min(u)<=max(u)<=T
        return prime(x-dot(a,u))
    return query,lambda:calls

def passive2(b,T,z,rng,query,cap):
    """Collect addresses, discarding only trivial composites forced by solved planes p<=z."""
    ps=moduli(b)
    unseen={p:[(1<<p)-1]*(p+1) for p in ps}
    missing={p:p*(p+1) for p in ps}
    filters=[]
    calls=0;count=0;throws=0
    while calls<cap and missing:
        i=rng.randint(1,T);j=rng.randint(1,T)
        if any((j if t==p else i+t*j)%p==r for p,t,r in filters):
            throws+=1
            continue
        calls+=1
        if not query((i,j)):continue
        count+=1
        for p in list(missing):
            a=i%p;h=j%p
            row=unseen[p];m=missing[p]
            for t in range(p+1):
                bit=1<<(h if t==p else (a+t*h)%p)
                if row[t]&bit:
                    row[t]^=bit
                    m-=1
            assert m>=1
            if m==1:
                del missing[p]
                if p<=z:
                    t,r=next((t,v.bit_length()-1) for t,v in enumerate(row) if v)
                    filters.append((p,t,r))
            else:missing[p]=m
    return dict(calls=calls,throws=throws,n=count,missing=missing)

def trial(args):
    stage,b,k,d,i,z,passive=args
    X=1<<b
    T=X//((4*d)<<k)
    x,a=hidden(stage,b,k,d,i)
    L=b*log(2)
    query,ncalls=oracle(x,a,T)
    schedule(b,d,z,k)
    t=process_time()
    r=measure(b,k,d,z,randgen(stage,'23/active',f'{b}/{k}/{d}',i),query,ceil(25*d*L**2/log(L)))
    active_cpu=process_time()-t
    assert ncalls()==r['calls']
    if 'answer' in r:
        xx,aa=r['answer']
        r['prediction']=nextgap(xx)
        assert (xx,aa)==(x,a)
        # Verify the gap by checking all intermediate integers.
        h=r['prediction']
        assert all(not prime(x+j) for j in range(1,h)) and prime(x+h)
        assert all(prime(x-dot(a,u)) for u in r['points'])
    if passive and d==2:
        q,c=oracle(x,a,T)
        t=process_time()
        r['passive']=passive2(b,T,z,randgen(stage,'23/passive',f'{b}/{k}/{d}',i),q,ceil(100*d*L**2/log(L)))
        passive_cpu=process_time()-t
        assert c()==r['passive']['calls']
    else:passive_cpu=0.
    return dict(b=b,k=k,d=d,i=i,x=x,a=a,**r),(active_cpu,passive_cpu)
