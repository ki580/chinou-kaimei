"""No x or a in this module. A one-bit query is the only external signal."""
from geometry import identity,solve,dot,axis_normal,certificate
from slots import schedule,moduli
from math import prod

def basis(d,p,rng):
    while True:
        E=[tuple(rng.randrange(p) for _ in range(d)) for i in range(d)]
        if solve(E,[0]*d,p) is not None:return E

class Local:
    def __init__(self,c,p,rng):
        self.c=tuple(x%p for x in c)
        self.p=p
        self.d=len(c)
        self.E=basis(self.d,p,rng)
        self.u=[list(range(1,p)) for _ in c]
        self.groups=[[i] for i in range(self.d)]
        self.n=0
        self.past=0
        self.g=None
        self.has_zero=None
    def propose(self,rng,sieved):
        p,d=self.p,self.d
        if self.g is not None:
            assert sieved
            while True:
                w=[rng.randrange(p) for _ in self.c]
                if dot(w,self.g)%p!=1:
                    return tuple((x+y)%p for x,y in zip(self.c,w)),None
        if self.n<d*(p-2):
            i=self.n//(p-2)
            t=rng.choice(self.u[i])
            return tuple((x+t*y)%p for x,y in zip(self.c,self.E[i])),t
        i,j=(v[0] for v in self.groups[:2])
        # 1 or 2 eliminates that group, 3 joins them. Every branch uses only the positive response.
        mask=rng.randrange(1,4)
        a=self.u[i][0] if mask&1 else 0
        b=self.u[j][0] if mask&2 else 0
        return tuple((x+a*y+b*z)%p for x,y,z in zip(self.c,self.E[i],self.E[j])),mask

    def update(self,q):
        d,p=self.d,self.p
        if self.n<d*(p-2):
            i=self.n//(p-2)
            self.u[i].remove(q)
        else:
            self.past+=1
            if q==3:
                self.groups[0].extend(self.groups.pop(1))
            else:
                self.groups.pop(q-1)
            if len(self.groups)==1:
                ones=self.groups[0]
                self.g=axis_normal(self.E,[u[0] for u in self.u],[int(i in ones) for i in range(d)],p)
                self.has_zero=len(ones)<d
                assert self.n==d*(p-1)-2
        self.n+=1

def lift(cells,ps,weights,M,T,rng):
    d=len(cells[0])
    # draw a uniformly allowed lattice point by restarting the *whole* draw on overflow
    k=(T+M-1)//M
    u=tuple((sum(x*w for x,w in zip(col,weights))-1)%M+1+M*rng.randrange(k) for col in zip(*cells))
    return u if max(u)<=T else None

def measure(b,logB,d,z,rng,query,cap):
    T=(1<<b)//((4*d)<<logB)
    ps=moduli(b)
    slots,stats=schedule(b,d,z,logB)
    sieve={p for p in ps if p<=z}
    calls=0
    throws=0
    while calls<cap:
        c=tuple(rng.randint(1,T) for _ in range(d))
        calls+=1
        if query(c):break
    else:return dict(error='anchor',calls=calls,stage=0)
    states={p:Local(c,p,rng) for p in ps}
    points=[c]; waits=[calls]
    for t,active in enumerate(slots,1):
        step=sorted(sieve.union(active))
        M=prod(step)
        assert M<=T
        weights=[(M//p)*pow(M//p,-1,p)%M for p in step]
        initial=calls
        while calls<cap:
            draws=[states[p].propose(rng,p in sieve) for p in step]
            u=lift([w[0] for w in draws],step,weights,M,T,rng)
            if u is None:
                throws+=1
                continue
            calls+=1
            if query(u):break
        else:return dict(error='cap',calls=calls,stage=t,throws=throws,points=points)
        waits.append(calls-initial)
        for p,(_,w) in zip(step,draws):
            if w is not None:states[p].update(w)
        points.append(u)
    # Give the independent verifier the pivot and an unordered set of positive addresses.
    result=certificate(b,logB,d,c,set(points))
    if result is None:return dict(error='certificate',calls=calls,stage=len(slots),points=points)
    return dict(calls=calls,throws=throws,points=points,waits=waits,answer=result,
                zero=[p for p,k in states.items() if k.has_zero])
