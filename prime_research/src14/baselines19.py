"""Kim Walisch primecount 9.1 and its bundled primesieve 12.18, single-thread."""
from ctypes import CDLL, c_int, c_int64, c_uint64,c_size_t, POINTER, byref
from pathlib import Path
import os
root=Path(__file__).resolve().parents[1]
dll=CDLL(str(root/'lab'/('pc91.dll' if os.name=='nt' else 'pc91.so')))
dll.primecount_set_num_threads(1)
dll.primesieve_set_num_threads(1)
for name in ['primecount_pi','primecount_nth_prime']:
    f=getattr(dll,name);f.argtypes=[c_int64];f.restype=c_int64
pi=dll.primecount_pi
nth=dll.primecount_nth_prime
pr=dll.primesieve_generate_primes
pr.argtypes=[c_uint64,c_uint64,POINTER(c_size_t),c_int]
pr.restype=POINTER(c_uint64)
dll.primesieve_free.argtypes=[POINTER(c_uint64)]
dll.primesieve_free.restype=None
def interval(lo,hi):
    n=c_size_t()
    p=pr(lo,hi,byref(n),13)
    if n.value>hi-lo+1: raise RuntimeError
    try:return [] if not n.value else p[:n.value]
    finally:dll.primesieve_free(p)
