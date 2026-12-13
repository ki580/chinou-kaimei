"""Exact and probabilistic procedures used by the prime-position experiments.

All offsets for history run BACKWARDS: i denotes x-i.  The future runs forwards.
Only the generator and the exact validation routines have a use for the true x.
No database, no serialized prime constants.  Python >=3.10.
"""
from math import isqrt, prod, log
from functools import lru_cache
from itertools import accumulate
from dataclasses import dataclass

@lru_cache(maxsize=32)
def primes_le(z):
    """Sieve of Eratosthenes, inclusive. Cached prime *bases*, not data labels."""
    if z < 2:
        return ()
    a = bytearray(b'\1')*(z+1)
    a[0:2] = b'\0\0'
    for i in range(2, isqrt(z)+1):
        if a[i]:
            a[i*i::i] = bytes((z-i*i)//i+1)
    return tuple(i for i in range(2,z+1) if a[i])

def sieve(start, length, primes):
    """1 on survivors of [start, start+length). Preserve small primes themselves."""
    if start < 2 or length < 0:
        raise ValueError("require start >= 2, length >= 0")
    mask = bytearray(b'\1')*length
    for p in primes:
        j = (-start) % p
        if start+j == p: j += p
        if j < length:
            mask[j::p] = bytes(1+(length-1-j)//p)
    return mask

def v_product(z):
    return prod(1.0-1.0/p for p in primes_le(z))

def prime(n):
    """Exact in the 64 bit range by deterministic SPRP bounds. Larger: FLINT."""
    n = int(n)
    if n < 2:
        return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    if n >= 1 << 64:
        from flint import fmpz
        return bool(fmpz(n).is_prime())
    # The first 12 prime bases suffice below 2^64 (Sorenson & Webster).
    d = n-1
    s = (d & -d).bit_length()-1
    d >>= s
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        r = pow(a,d,n)
        if r == 1 or r == n-1:
            continue
        for j in range(1,s):
            r = r*r % n
            if r == n-1: break
        else: return False
    return True

def prime_flags(start, length, cutoff=300, test=prime):
    a = sieve(start, length, primes_le(cutoff))
    if start+length-1 > cutoff*cutoff:
        for i,v in enumerate(a):
            if v and not test(start+i): a[i] = 0
    return a

def future_candidates(x, H, z):
    if z >= x: raise ValueError("cutoff too large")
    return [j for j,b in enumerate(sieve(x+1,H,primes_le(z)),1) if b]

def future_exact(x, H, z=97, test=prime):
    return [j for j,b in enumerate(prime_flags(x+1,H,z,test),1) if b]

def next_exact(x, r=1, cap=10000, z=97, test=prime):
    """r displacements relative to x; None on cap. No lookup of ground truth."""
    if r == 0: return ()
    out = []
    step = max(32,int(2*r*log(max(x,3))))
    for left in range(1,cap+1,step):
        mask = sieve(x+left,min(step,cap+1-left),primes_le(z))
        for j,v in enumerate(mask):
            if v and test(x+left+j):
                out.append(left+j)
                if len(out) >= r: return tuple(out)
    return None

def past_offsets(x,H,z):
    """Only a rough-number mask, without true primality labels."""
    if x-H <= z: raise ValueError("x-H must exceed z")
    a = sieve(x-H,H,primes_le(z))
    return [j for j,v in enumerate(reversed(a),1) if v]

def history_offsets(gaps):
    """Chronological consecutive prime gaps, up to the current prime."""
    if not all(isinstance(g,int) and g>0 for g in gaps):
        raise ValueError("Expected positive integer gaps")
    return [0,*accumulate(reversed(gaps))]

def unseen(offsets, p):
    return set(range(p)).difference(t % p for t in offsets)

def crt_step(x,M,a,p):
    """Canonical x mod M, new modulus p coprime to M."""
    return x+M*(((a-x)*pow(M,-1,p)) % p), M*p

def first_in(x,M,lo):
    return lo + (x-lo)%M

@dataclass(frozen=True)
class Congruence:
    value: int
    modulus: int
    used: tuple
    def unique(self,lo,hi):
        candidate = first_in(self.value,self.modulus,lo)
        if candidate >= hi: raise ValueError("history incompatible with interval")
        return candidate if candidate+self.modulus >= hi else None

def singletons(offsets, z, stop=None):
    """Intersection of one-missing-residue constraints. No absolute position input."""
    if not offsets: return Congruence(0,1,())
    x,M,used = 0,1,[]
    for p in primes_le(min(z,len(offsets)+1)):
        missing = unseen(offsets,p)
        if len(missing) == 0: raise ValueError("no possible residue")
        if len(missing) == 1:
            a = missing.pop()
            x,M = crt_step(x,M,a,p)
            used.append((p,a))
            if stop is not None and M >= stop: break
    return Congruence(x,M,tuple(used))

def singleton_threshold(offsets,z,width):
    """Return (number of observations, last offset, congruence). Monotone.
    The product criterion is independent of the true label. None on censoring.
    """
    if not offsets or width<=1: raise ValueError("nonempty offsets and width > 1 required")
    completed = []
    for p in primes_le(min(z,len(offsets)+1)):
        flags = bytearray(p)
        need = p-1
        for i,t in enumerate(offsets,1):
            r = t % p
            if not flags[r]:
                flags[r] = 1
                need -= 1
                if not need:
                    completed.append((i,p,flags.index(0)))
                    break
    x,M,used = 0,1,[]
    for i,p,a in sorted(completed):
        x,M = crt_step(x,M,a,p)
        used.append((p,a))
        if M>=width:
            return i,offsets[i-1],Congruence(x,M,tuple(used))
    return None

def constraints(offsets, z):
    out = {}
    for p in primes_le(z):
        m = unseen(offsets,p)
        if not m: raise ValueError("inconsistent observations")
        out[p] = tuple(sorted(m))
    return out

def crt_list(lo,hi,allowed,limit=200000):
    """Small instance baseline. Exact list or None on work limit.
    Uses singleton congruences first, then a branching CRT and direct filtering.
    """
    R = hi-lo
    M = 1
    values = [0]
    items = sorted(allowed.items(), key=lambda item: (len(item[1]),-item[0]))
    for k,(p,U) in enumerate(items):
        span = (R+M-1)//M
        if span*len(values) <= limit and (span <= len(U) or span <= 8):
            break
        if len(U)*len(values)>limit: return None
        inv = pow(M,-1,p)
        new = []
        for x in values:
            for a in U:
                y = x+M*(((a-x)*inv)%p)
                if first_in(y,M*p,lo)<hi: new.append(y)
        M *= p
        values = new
        if not values: return []
    else: k = len(items)
    if len(values)*((R+M-1)//M)>limit: return None
    remaining = [(p,set(U)) for p,U in items[k:]]
    return sorted(y for x in values for y in range(first_in(x,M,lo),hi,M)
                  if all(y%p in U for p,U in remaining))

def exact_origins(offsets, values, test=prime):
    """Compare every bit of the *past*. Take 0 as the current prime."""
    if values is None: return None
    if not offsets or offsets[0]!=0: raise ValueError("first observation must be 0")
    H = offsets[-1]
    expected = bytearray(H+1)
    for t in offsets: expected[H-t] = 1
    out = []
    for x in values:
        if x-H < 2: continue
        if any(not test(x-d) for d in offsets[:6]): continue
        if prime_flags(x-H,H+1,97,test)==expected: out.append(x)
    return out

def compatible_mask_origins(offsets, values, H, z):
    if values is None: return None
    return [x for x in values if past_offsets(x,H,z)==list(offsets)]

def predict_gaps(lo,hi,gaps,z=97,r=1,cap=10000,limit=200000,use_lattice=True):
    """Blind. Input includes [lo,hi) but not x. Returns evidence and displacements."""
    S = history_offsets(gaps)
    if lo-S[-1]<=z: raise ValueError("range starts too close to small primes")
    C = singletons(S,z,hi-lo)
    x = C.unique(lo,hi)
    if x is not None:
        if not exact_origins(S,[x]): raise ValueError("no origin for the given history")
        return dict(method="singleton",origins=[x],forecast=next_exact(x,r,cap))
    U = constraints(S,z)
    values = crt_list(lo,hi,U,limit)
    method = 'enumeration'
    if values is None and use_lattice:
        from lattice import recover
        values,cert = recover(lo,hi,U)
        method = 'lattice'
    if values is None:
        return dict(method='limit',origins=None,forecast=None)
    values = exact_origins(S,values)
    if not values: raise ValueError("no origin for the given history")
    answers = {next_exact(y,r,cap) for y in values}
    return dict(method=method,origins=values,
                forecast=answers.pop() if len(answers)==1 else None)
