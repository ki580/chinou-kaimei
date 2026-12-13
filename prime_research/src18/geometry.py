"""Verification from unordered positive points. No schedule, no random bases, no truth."""
from itertools import product
from math import gcd,prod
from flint import fmpz_mat
from slots import moduli

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))
def solve(mat,rhs,p):
    d=len(rhs)
    aug=[list(a)+[b] for a,b in zip(mat,rhs,strict=True)]
    for j in range(d):
        k=next((k for k in range(j,d) if aug[k][j]%p),None)
        if k is None:return None
        aug[j],aug[k]=aug[k],aug[j]
        v=pow(aug[j][j],-1,p)
        aug[j]=[(x*v)%p for x in aug[j]]
        for i in range(d):
            if i==j: continue
            v=aug[i][j]
            aug[i]=[(x-v*y)%p for x,y in zip(aug[i],aug[j])]
    return tuple(a[-1] for a in aug)
def identity(d):
    return [tuple(int(i==j) for j in range(d)) for i in range(d)]

def axis_normal(basis,h,flags,p):
    return solve(basis,[pow(hi,-1,p)*t for hi,t in zip(h,flags,strict=True)],p)

def verify_local(c,points,p):
    d=len(c)
    diffs={tuple((x-y)%p for x,y in zip(a,c,strict=True)) for a in points}
    assert (0,)*d in diffs
    if len(diffs)<d*(p-1):return None
    if p==2:
        lines=identity(d)
        h=[1]*d
    else:
        occ={}
        for dr in sorted(diffs):
            r=next((x for x in dr if x),0)
            if not r:continue
            v=pow(r,-1,p)
            e=tuple(t*v%p for t in dr)
            occ.setdefault(e,set()).add(r)
        # A completely occupied line forces the corresponding dual coordinate to zero.
        lines=[]
        h=[]
        piv={}
        for e,R in occ.items():
            if len(R)<p-2:continue
            w=e
            for k,v in piv.items():
                w=[(x-w[k]*y)%p for x,y in zip(w,v)]
            k=next((i for i,x in enumerate(w) if x),None)
            if k is None:continue
            v=pow(w[k],-1,p)
            piv[k]=[x*v%p for x in w]
            lines.append(e)
            h.append(next((r for r in range(1,p) if r not in R),1))
            if len(lines)==d:break
        if len(lines)<d:return None
    found=[]
    for mask in product((0,1),repeat=d):
        if not any(mask):continue
        g=axis_normal(lines,h,mask,p)
        if all(dot(g,dr)%p!=1 for dr in diffs):
            found.append(g)
    if len(found)!=1:return None
    g=found[0]
    return (g,(dot(g,c)+1)%p,len(diffs))

def crt(res,ps):
    D=prod(ps)
    return sum((D//p)*pow(D//p,-1,p)*r for r,p in zip(res,ps,strict=True))%D

def certificate(b,logB,d,c,points):
    """Enough rich lines through the supplied positive pivot; all other order information discarded."""
    B=1<<logB;X=1<<b
    T=X//(4*d*B)
    ps=moduli(b)
    D=prod(ps)
    if len(points)!=d*(ps[-1]-1) or len(set(points))!=len(points):return None
    if any(len(u)!=d or min(u)<1 or max(u)>T for u in points):return None
    rec={p:verify_local(c,points,p) for p in ps}
    if not all(rec.values()):return None
    assert D>=X and rec[ps[-1]][2]==len(points)
    vec=[crt([rec[p][0][i] for p in ps],ps) for i in range(d)]
    m=fmpz_mat([vec]+[[D*x for x in r] for r in identity(d)])
    mat=fmpz_mat(m.hnf().tolist()[:d])
    t=list(map(int,mat.lll().tolist()[0]))
    if max(map(abs,t))*2*B>=D:return None
    h=gcd(*t)
    a=tuple(x//h*(1 if t[0]>0 else -1) for x in t)
    if min(a)<=0 or max(a)>B or 2*max(a)<B:return None
    residues=[]
    for p in ps:
        g,k,_=rec[p]
        j=next(i for i,x in enumerate(g) if x)
        r=a[j]*pow(g[j],-1,p)%p
        if not r or any((x-r*y)%p for x,y in zip(a,g)):return None
        residues.append(r*k%p)
    x=(crt(residues,ps)-X)%D+X
    if x>=2*X:return None
    return x,a
