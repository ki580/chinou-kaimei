"""Scaled tests of sections 375-378 including the adjoint.
Use dense Fourier matrices and uncompressed residues. No asymptotic timings.
"""
from math import lcm,prod
from functools import lru_cache
from itertools import combinations
import hashlib,sys
import numpy as np
from plan import DATA,ROOT,pack,randgen,digest,read
assert __debug__
q=769
g=next(a for a in range(2,q) if pow(a,384,q)!=1 and pow(a,256,q)!=1)
e=12;s=3;t=24;f=t//(4*s)
def inv(a):return pow(int(a),-1,q)

def solve(A,v):
    n=len(A)
    M=np.column_stack([A,v])%q
    for k in range(n):
        j=next(i for i in range(k,n) if M[i,k])
        M[[k,j]]=M[[j,k]]
        M[k]=M[k]*inv(M[k,k])%q
        z=M[k].copy()
        M=(M-M[:,k,None]*z)%q
        M[k]=z
    assert np.array_equal(M[:,:n],np.eye(n,dtype=int))
    return M[:,-1]

def powers(p):
    """A Kummer basis of F_q[z]/Phi_p. Return z in F_q[theta]."""
    m=p-1
    assert e%m==0 and (q-1)%e==0
    omega=pow(g,(q-1)//m,q)
    u=next(j for j in range(1,p) if len({pow(j,i,p) for i in range(m)})==m)
    alpha=np.zeros(p,dtype=np.int64)
    for i in range(m):alpha[pow(u,i,p)]=pow(omega,-i,q)
    a=np.zeros(p,dtype=np.int64);a[0]=1
    C=[]
    for _ in range(m):
        C.append(a[:-1])
        b=np.convolve(a,alpha)
        b[:p-1]+=b[p:]
        a=(b[:p]-b[p-1])%q
    assert not np.any(a[1:]) and a[0]
    b=next(j for j in range(q-1) if pow(g,j,q)==a[0])
    co=solve(np.array(C).T,np.eye(m,dtype=np.int64)[1])
    z=np.zeros(e,dtype=np.int64)
    for j,c in enumerate(co):
        l,r=divmod(j*b*(e//m),e)
        z[r]+=c*pow(g,l,q)
    z%=q
    Z=np.zeros((p+1,e),dtype=np.int64);Z[0,0]=1
    for j in range(p):
        tmp=np.convolve(Z[j],z)
        tmp[:e-1]+=tmp[e:]*g
        Z[j+1]=tmp[:e]%q
    assert not np.any(Z[:-1].sum(axis=0)%q)
    assert np.array_equal(Z[0],Z[-1])
    return Z[:-1]

@lru_cache(None)
def matrix(p,h):
    # row vectors x @ M
    Z=powers(p);delta=e//h
    assert not any(np.any(v) for j,v in enumerate(Z.T) if j%delta)
    Z=Z[:,::delta]
    d=np.arange(p)
    M=np.empty((p,h,p,h),dtype=np.int64)
    for r in range(h):
        W=np.roll(Z,r,axis=1)
        W[:,:r]=W[:,:r]*g%q
        M[:,r]=W[d[:,None]*d%p]
    return M.reshape(p*h,p*h)

def dft(x,i,transpose=False):
    # last axis field, penultimate axis jet u
    p,h=x.shape[i],x.shape[-1]
    z=np.moveaxis(x,i,-2)
    M=matrix(p,h)
    y=z.reshape(-1,p*h)@(M.T if transpose else M)
    return np.moveaxis((y%q).reshape(z.shape),-2,i)

def mult(A,B):
    # E_I[u]/(u^d) on the last two axes
    d,h=A.shape[-2:]
    assert (d,h)==B.shape[-2:]
    z=np.zeros_like(A)
    for j in range(h):
        tmp=np.roll(A,j,axis=-1)
        tmp[...,:j]*=g
        for k in range(d):
            z[...,k:,:]+=tmp[...,:d-k,:]*B[...,k:k+1,j:j+1]
    return z%q

def lagrange(xs,ys):
    """xs sampling nodes, ys desired nodes."""
    return np.array([[prod((y-z)*inv(x-z)%q for z in xs if z!=x)%q
                       for x in xs] for y in ys],dtype=np.int64)
a=list(range(1,f+1)); work=list(range(f+1,t+f+1))
weights=lagrange(work,a).sum(axis=0)%q
@lru_cache(None)
def code_matrix(bans):
    xs=a+[work[i] for i in bans]
    U=lagrange(xs,work)[:,:f]
    assert not np.any(U[list(bans)])
    assert np.array_equal(lagrange(work,a)@U%q,np.eye(f,dtype=int))
    return U

def codes(rng,shape):
    cy=[]
    for _ in range(prod(shape)):
        bad=tuple(sorted(rng.sample(range(t),rng.randrange(f+1))))
        cy.append(code_matrix(bad))
    return np.stack(cy,axis=1).reshape(t,*shape,f)

@lru_cache(None)
def twiddle(h,d,omit):
    l=e//h
    D=1<<(s*l-1).bit_length()
    assert (q-1)%D==0
    xi=pow(g,(q-1)//D,q)
    E=np.array([[pow(xi,j*r,q) for r in range(l)] for j in range(D)],dtype=np.int64)
    W=np.zeros((D,d,h),dtype=np.int64)
    for b in range(1 if omit else s):
        for j in range(D):
            W[j,0,b%h]+=pow(g,b//h,q)*pow(xi,-j*b*l,q)*inv(D)
    return E,W%q

def gradient(A,B,I,omit=False):
    """Joint transform product for one work point and pullback to tester."""
    outer=[i for i in range(A.ndim-2) if i not in I]
    h=lcm(*(A.shape[i]-1 for i in I))
    d=A.shape[-2]
    E,W=twiddle(h,d,omit)
    def change(x):
        for i in outer:x=dft(x,i)
        y=np.einsum('...uhl,jl->...juh',x.reshape(*x.shape[:-1],h,e//h),E)%q
        for i in I:y=dft(y,i)
        return y
    z=mult(mult(change(A),change(B)),W)
    # [theta_I^0 u^(d-1)] giving the dot-product dual
    y=z[...,::-1,:].copy()
    y[...,1:]=g*z[...,::-1,:0:-1]%q
    for i in reversed(I):y=dft(y,i,True)
    v=np.einsum('...juh,jl->...uhl',y,E).reshape(A.shape)%q
    for i in reversed(outer):v=dft(v,i,True)
    return v

def encoded(A,B,rng,omit=False,wrong=False):
    axes=A.shape[:-2];p0=axes[0];rest=axes[1:]
    subsets=[c for i in range(len(rest)+1) for c in combinations(range(len(rest)),i)]
    A=dft(A,0);B=dft(B,0);T=np.zeros_like(A)
    C=[codes(rng,rest) for _ in range(s)]
    for k in range(0,p0,f):
        rr=min(p0-k,f)
        for b in range(t):
            def apply(c,x):
                return (np.moveaxis(c[b,...,:rr],-1,0)[...,None,None]*x[k:k+rr]).sum(axis=0)%q
            y=gradient(apply(C[0],A),apply(C[1],B),subsets[b%len(subsets)],omit)
            m=(b+1)%t if wrong else b
            T[k:k+rr]+=y*np.moveaxis(C[2][m,...,:rr],-1,0)[...,None,None]*weights[b]
    return dft(T%q,0,True)*inv(prod(axes))%q

def product(A,B,axes,w,rng,negative=None):
    d=s*w if w!=1 else 1
    l=e//s;N=prod(axes);K=N//s;M=w*l*K
    assert len(A)==len(B)==M and 2*(l-1)<e
    def position(k):return tuple(k%p for p in axes)
    def embed(a):
        X=np.zeros((*axes,d,e),dtype=np.int64)
        for i in np.flatnonzero(a):
            b=i%w;j=(i//w)%l;k=i//(w*l)
            X[(*position(k),b,j)]=a[i]%q
        return X
    y=encoded(embed(A),embed(B),rng,omit=negative=='carry',wrong=negative=='code')
    out=np.zeros(2*M-1,dtype=np.int64)
    for k in range(2*K-1):
        h=position(-k)
        for j in range(2*l-1):
            fac=inv(g) if j else 1
            for b in range(2*w-1):
                out[b+w*j+w*l*k]+=fac*y[(*h,d-1-b,(-j)%e)]
    return out%q

def trial(stage,idx,axes,w,density,negative):
    M=w*(e//s)*(prod(axes)//s)
    rng=randgen(stage,'20/tensor',idx)
    A,B=[np.array([rng.randrange(-100,101) if rng.randrange(100)<density else 0
                 for _ in range(M)],dtype=np.int64) for _ in range(2)]
    A[0]=1;B[0]=-3;A[-1]=18;B[-1]=41
    expect=np.convolve(A,B)%q
    state=rng.getstate()
    y=product(A,B,axes,w,rng)
    assert np.array_equal(y,expect),np.flatnonzero((y-expect)%q)[:20]
    row=dict(case=idx,axes=axes,w=w,inputs=[int(np.count_nonzero(X)) for X in (A,B)],
             M=M,N=prod(axes),outputs=len(y),sha256=hashlib.sha256(y.astype('<i8').tobytes()).hexdigest(),
             success=True)
    for defect in negative:
        rng.setstate(state)
        z=product(A,B,axes,w,rng,defect)
        fails=np.flatnonzero(z!=expect)
        assert len(fails)
        i=fails[0]
        row[defect]=dict(mismatches=len(fails),first=[int(i),int(expect[i]),int(z[i])])
    print(row,flush=True)
    return row

def go(stage):
    cases={'dev':[((5,3,7),1,40,['carry','code']),((5,3,7),2,60,['carry','code'])],
           'eval':[((5,7,3),1,93,['carry','code']),((7,5,3),2,30,['carry','code']),
                   ((13,5,3),2,10,['carry','code']),((7,5,3,13),1,11,['carry']),
                   ((13,5,3,7),2,98,['code'])]}
    base=DATA/'v20'
    p=base/'tensor_freeze.json'
    import json
    meta=dict(cases=json.loads(json.dumps(cases)),source={x:digest(ROOT/x) for x in ('src15/tensor20.py','src/plan.py')})
    if stage=='freeze':
        if p.exists():assert read(p)==meta
        else:pack(p,meta)
        return
    if stage=='eval':assert read(p)==meta
    out=[trial(stage,i,*v) for i,v in enumerate(cases[stage])]
    pack(base/stage/'tensor.json',dict(q=q,g=g,s=s,t=t,f=f,e=e,cases=out))
if __name__=='__main__':go(sys.argv[1])
