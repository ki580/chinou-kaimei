"""A sample, its blinded scores and two position decoders, V22."""
from core import primes_le, first_in, singletons, next_exact
from plan import randgen
from math import log, ceil
import gmpy2
from flint import fmpz
import time

EXACT_TO=197
LIMIT=2**15
def proof(a):
    return bool(fmpz(int(a)).is_prime())
def ok(a,b):
    return bool(gmpy2.is_prime(a,25) and (b>EXACT_TO or proof(a)))

def draw(stage,b,i,k):
    rand=randgen(stage,'22/input',b,i)
    X=1<<b
    n=0
    while True:
        n+=1
        x=rand.randrange(X+1,2*X,2)
        if ok(x,b):
            break
    # Previous BPSW candidates, and an extra proof for every candidate up to EXACT_TO.
    a=gmpy2.mpz(x)
    history=[]
    tests=0
    while len(history)<k:
        a=gmpy2.prev_prime(a)
        tests+=1
        if b>EXACT_TO or proof(a):
            history.append(x-int(a))
    assert history[-1]<X//2
    return x,history,n,tests

def scores(b,s):
    """Only the positive offsets are used, even though x itself is prime."""
    L=b*log(2)
    qs=primes_le(int(2*L))
    w=list(map(log,qs))
    s1=[0.]*(len(s)+1)
    s2=[0.]*(len(s)+1)
    for p,weight in zip(qs,w):
        seen=bytearray(p)
        count=p
        s2[0]+=weight/count
        for j,x in enumerate(s,1):
            u=x%p
            if seen[u]:continue
            seen[u]=1
            s2[j]+=weight/((count-1)*count)
            count-=1
            if count==1:
                s1[j]+=weight
                break
    r=[]
    for d in (s1,s2):
        for j in range(1,len(d)):
            d[j]+=d[j-1]
        k=next((i for i,u in enumerate(d) if u>=L),None)
        if k is not None:
            assert d[k]-L>1e-10 and L-d[k-1]>1e-10
        r.append((k,d))
    return r

def lattice_substitute(b,s):
    """Capped explicit CRT list. Has no claim to worst-case polynomial time.
    A returned coordinate is certified whenever the supplied marks are primes.
    """
    X=1<<b
    qlist=primes_le(int(2*b*log(2)))
    options=[]
    for q in qlist:
        missing=set(range(1,q)).difference(a%q for a in s)
        if not missing:raise ValueError('inadmissible mark set')
        options.append((len(missing),-q,missing))
    options.sort()
    # Greedily use singleton congruences, then cheaper sets. Estimate the size
    # before materializing. Try direct enumeration inside X, as well.
    best=2*X
    count=M=1
    for j,(length,nq,_) in enumerate(options):
        q=-nq
        count*=length
        M*=q
        cost=count*((X+M-1)//M)
        if cost<best:
            best=cost; used=j+1
        if M>=X:break
    if best>LIMIT:return dict(cost=best,state='cap')
    T=[0]
    M=1
    for _,nq,allowed in options[:used]:
        q=-nq
        inv=pow(M,-1,q)
        T=[a+M*((r-a)*inv%q) for a in T for r in allowed]
        M*=q
    A=[]
    for a in T:
        for y in range(first_in(a,M,X),2*X,M):
            if all(y%(-nq) in allowed for _,nq,allowed in options[used:]):
                A.append(y)
    keep=len(A);steps=0
    assert keep
    for a in [0,*s[:12]]:
        if len(A)==1:break
        A=[y for y in A if gmpy2.is_prime(y-a,25)]
        steps+=1
        assert A
    return dict(cost=best,list=keep,steps=steps,state='success' if len(A)==1 else 'tie',
                value=A[0] if len(A)==1 else None)

def solve(b,s,model):
    r=scores(b,s)
    L=b*log(2)
    k1,k2=(a[0] for a in r)
    res=dict(k1=k1,k2=k2,vals=[[u[obj['m']] for obj in h['curve']] for (_,u),h in zip(r,model['models'])])
    X=1<<b
    if k1 is not None:
        crt=singletons(s[:k1],int(2*L))
        assert crt.modulus>=X and singletons(s[:k1-1],int(2*L)).modulus<X
        y=crt.unique(X,2*X)
        assert y
        res['crt']=y
    if k2 is not None:
        res['list']=lattice_substitute(b,s[:k2])
    y=res.get('crt') or res.get('list',{}).get('value')
    if y:
        res['future']=next_exact(y,1,ceil(L**4),97,lambda a:ok(a,b))[0]
    return res

def sample(arg):
    stage,model,i=arg
    b=model['b']
    t=time.process_time()
    x,s,n,u=draw(stage,b,i,model['maxk'])
    t1=time.process_time()
    res=solve(b,s,model)
    t2=time.process_time()
    assert res.get('crt',x)==x and (res.get('list',{}).get('value') or x)==x
    truth=int(gmpy2.next_prime(x))-x
    assert res.get('future',truth)==truth and ok(x+truth,b)
    res.update(i=i,b=b,x=x,g=truth,s=s,rejection_trials=n,history_trials=u)
    return res,(t1-t,t2-t1,time.process_time()-t2)
