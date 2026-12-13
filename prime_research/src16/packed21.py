"""Faithfully small bivariate packed transform; use FLINT for the scalar circuits.
The returned references use only the raw integer arrays."""
from flint import fq_default_ctx, fq_default_poly_ctx
import numpy as np, math

def packed(p,m,W,rows,K,seed):
    E=fq_default_ctx(p,m,'y')
    P=fq_default_poly_ctx(E)
    b=1<<((m//2).bit_length()-1)
    J=1<<(2*((rows+b-1)//b)-2).bit_length()
    g=E.gen()
    # Some FLINT defaults choose a nonprimitive root for large fields.
    for i in range(1,256):
        pts=[g**j for j in range(J)]
        if all(x!=1 for x in pts[1:]):break
        g=E.gen()**2+E.gen()+i
    assert len({repr(y) for y in pts})==J
    G=P([1])
    for t in pts:G*=P([-t,1])
    H=P(list(reversed(G.coeffs())))
    inv=[1/G.derivative()(t) for t in pts]
    rng=np.random.default_rng(seed)
    n=W*rows
    ref=np.zeros(2*n-1,dtype=np.int64)
    agg=[P([]) for _ in range(J)]
    colcount=0
    def forward(A):
        a=A.reshape(rows,W);l=[]
        for col in a.T:
            fb=P([E(col[i:i+b].tolist()) for i in range(0,rows,b)])
            l.append([fb(y) for y in pts])
        return [P(list(v)) for v in zip(*l)]
    for k in range(K):
        A,C=rng.integers(0,p,(2,rows,W))
        for X in (A,C):
            if K>1:X[:,rng.choice(W, W//2, replace=False)]=0
            colcount+=int(X.any(axis=0).sum())
        A=A.ravel();C=C.ravel()
        ref+=np.convolve(A,C)
        agg=[t+a*c for t,a,c in zip(agg,forward(A),forward(C))]
    out=np.zeros(2*n*2+2*W*m,dtype=np.int64)
    dropped=np.zeros_like(out)
    wrong=np.zeros_like(out)
    for col in range(2*W-1):
        weights=P([t[col]*z for t,z in zip(agg,inv)])
        # powers of g make this evaluation the transposed Vandermonde
        V=P([weights(y) for y in pts])
        r=V*H
        for i in range(J):
            for a,c in enumerate(r[J-1-i].to_list()):
                if not c:continue
                out[(i*b+a)*W+col]+=int(c)
                if a<b:dropped[(i*b+a)*W+col]+=int(c)
                wrong[(i*b+a)*W+col%W]+=int(c)
    expected=np.zeros_like(out);expected[:len(ref)]=ref
    def diff(v):return int(np.count_nonzero((v-expected)%p))
    assert diff(out)==0
    return dict(p=p,m=m,b=b,W=W,J=J,rows=rows,K=K,occupied=colcount,used=2*n-1,errors=diff(out),
                drop_basis=diff(dropped),drop_horizontal=diff(wrong))
