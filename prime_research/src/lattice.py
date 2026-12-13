"""Exact recovery from lists of permitted residues. See proofs/03_gaps.md.
FLINT performs LLL and integer polynomial factorization. Completeness is checked
with integers once a short polynomial is found. None means no certificate.
"""
from math import prod, log, inf
from core import crt_step, first_in

def modular_poly(roots,p):
    coeff = [1]
    for a in roots:
        coeff = [((coeff[j-1] if j else 0) - (a*coeff[j] if j<len(coeff) else 0)) % p
                 for j in range(len(coeff)+1)]
    return coeff

def basis(d, radius, U):
    """Row basis, coefficient order low-to-high, all U sizes < d."""
    N = prod(U)
    polys = {p:modular_poly(roots,p) for p,roots in U.items()}
    factors = {p:(N//p)*pow(N//p,-1,p) for p in U}
    powers = [radius**j for j in range(d)]
    rows=[]
    for j in range(d):
        C = prod(p for p,v in U.items() if len(v)>j)
        row = [0]*d
        for p,v in U.items():
            a = len(v)
            if j<a: continue
            c = C%p
            for k,r in enumerate(polys[p][:-1]):
                row[j-a+k] += factors[p]*((r*c)%p)
        for k in range(j):
            row[k] = ((row[k]+N//2)%N-N//2)*powers[k]
        row[j] = C*powers[j]
        rows.append(row)
    return rows,N,powers

def verify_certificate(cert, allowed, lo, hi):
    """Sufficient conditions for a short polynomial to cover *all* solutions."""
    if cert.get("kind")!="short_poly" or lo>=hi: return False
    if not all(type(cert.get(k)) is int for k in ("origin","step","radius")): return False
    O,M,R = cert["origin"],cert["step"],cert["radius"]
    if R<0 or M<1: return False
    small = {p:a[0] for p,a in allowed.items() if len(a)==1}
    if M!=prod(small) or any(O%p!=a for p,a in small.items()): return False
    if O-(R+1)*M>=lo or O+(R+1)*M<hi: return False
    coeff=cert.get("coeff")
    if not coeff or not all(type(c) is int for c in coeff) or not any(coeff): return False
    P=cert.get("primes")
    if not P or not all(type(p) is int and p>=2 for p in P): return False
    if len(set(P))!=len(P) or any(p not in allowed or M%p==0 for p in P): return False
    if sum(abs(c)*R**j for j,c in enumerate(coeff))>=prod(P): return False
    for p in P:
        for a in allowed[p]:
            t=(a-O)*pow(M,-1,p)%p
            r=0
            for c in reversed(coeff): r=(r*t+c)%p
            if r: return False
    return True

def recover(lo,hi,allowed,max_dim=48,tries=4,dim=None):
    """Enumerate all integers satisfying every residue-list restriction.
    A resource limit or an inconclusive polynomial gives (None,reason).
    Keys are distinct primes. Values are nonrepeating canonical residues.
    """
    from flint import fmpz_mat, fmpz_poly
    if lo>=hi: return [],dict(kind="empty")
    x,M=0,1
    for p,v in allowed.items():
        if not v: return [],dict(kind="empty")
        if len(v)==1: x,M=crt_step(x,M,v[0],p)
    start=first_in(x,M,lo)
    def valid(y): return lo<=y<hi and all(y%p in v for p,v in allowed.items())
    n=(hi-1-start)//M+1
    if n<=1: return ([start] if valid(start) else []),dict(kind="singleton",step=M)
    R=n//2
    O=start+R*M
    if dim is not None: max_dim=dim
    U={p:tuple((a-O)*pow(M,-1,p)%p for a in v) for p,v in allowed.items()
       if 1<len(v)<max_dim}
    # Rank dimensions by expected log improvement over the trivial constant N.
    scores=[]
    for d in ([dim] if dim is not None else range(3,max_dim+1)):
        gain=sum((1-len(v)/d)*log(p) for p,v in U.items() if len(v)<d)
        if gain>0: scores.append((gain-(d-1)*log(R)/2-log(d)/2,d))
    trials=[]
    for gain,d in sorted(scores,reverse=True)[:tries]:
        A={p:v for p,v in U.items() if len(v)<d}
        rows,N,powers=basis(d,R,A)
        reduced=fmpz_mat(rows).lll().tolist()
        short=min(reduced,key=lambda row:sum(abs(t) for t in row))
        cost=int(sum(abs(t) for t in short))
        trials.append([d,len(A),gain,cost.bit_length()-N.bit_length()])
        if cost>=N: continue
        coeff=[int(t//scale) for t,scale in zip(short,powers)]
        cert=dict(kind="short_poly",origin=O,step=M,radius=R,primes=sorted(A),
                  coeff=coeff,dim=d,trials=trials)
        if not verify_certificate(cert,allowed,lo,hi): raise ArithmeticError("invalid certificate")
        roots=sorted({O+M*int(t) for t,k in fmpz_poly(coeff).roots()})
        return [y for y in roots if valid(y)],cert
    return None,dict(kind="inconclusive",trials=trials)

def two_roots_demo(bits=256):
    """Two widely separated allowed positions. No singleton at any modulus."""
    from core import primes_le, crt_list
    lo=1<<bits
    hi=lo*2
    first=lo+(lo//9)+31
    second=lo+(lo*7//9)+73
    U={}
    for p in primes_le(10*bits):
        if (first-second)%p:
            U[p]=tuple(sorted((first%p,second%p)))
    values,cert=recover(lo,hi,U)
    return dict(bits=bits,lo=lo,hi=hi,planted=[first,second],recovered=values,
                constraints=U,cert=cert,branch_cap_200000=crt_list(lo,hi,U,200000))

if __name__=="__main__":
    import json
    print(json.dumps(two_roots_demo(),indent=2))
