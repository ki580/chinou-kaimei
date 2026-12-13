"""Gap-rank worlds. Enumerate ordered blocks of sites separated by larger gaps.
A selected block of r sites contributes r-1 monotone internal gaps; each
crossing contributes the largest boundary between successive nonempty blocks.
A template certificate works for EVERY selection with two heavy blocks.
"""
from itertools import permutations, product
from pathlib import Path
import json
import argparse


def valleys(n):
    for p in permutations(range(1, 2*n)):
        if all(p[j-1] < p[j] > p[j+1] for j in range(1, 2*n-1, 2)):
            yield p


def paths(vals, dirs, counts):
    r=[]
    left=-1
    for j,c in enumerate(counts):
        if not c:
            continue
        if left>=0:
            r.append((max(vals[2*left+1:2*j:2]), 0))
        r.extend((vals[2*j],dirs[j]*i) for i in range(c-1))
        left=j
    return tuple(r)


def order(seq):
    ordered = sorted(seq)
    return ''.join(str(ordered.index(x)+1) for x in seq)


def observed(r, m):
    return {order(r[i:i+m]) for i in range(len(r)-m+1)}


def all_counts(n, m):
    # Between two consecutive heavy blocks there are only light/empty ones.
    for d in range(1,n):
        for i in range(n-d):
            for middle in product(range(m+1),repeat=d-1):
                yield (0,)*i+(m+1,)+middle+(m+1,)+(0,)*(n-d-i-1)


def forced(vals,dirs,m):
    ans = None
    monotones = {''.join(map(str,s)) for s in (range(1,m+1),range(m,0,-1))}
    for counts in all_counts(len(dirs),m):
        s=observed(paths(vals,dirs,counts),m)
        ans = s if ans is None else ans&s
        if not ans-monotones:
            break
    return ans


def enumerate_templates(n,m):
    cert={}
    for v in valleys(n):
        for dirs in product([-1,1],repeat=n):
            for pat in forced(v,dirs,m):
                cert.setdefault(pat, (v,dirs))
    return dict(sorted(cert.items()))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--blocks',default=4,type=int)
    parser.add_argument('--sizes',default='3,4')
    parser.add_argument('--out',default=None)
    args=parser.parse_args()
    result={}
    for m in map(int,args.sizes.split(',')):
        cert=enumerate_templates(args.blocks,m)
        result[m]=cert
        print(m,len(cert),' '.join(cert),flush=True)
    if args.out: Path(args.out).write_text(json.dumps(result,indent=1)+'\n',encoding='utf-8')
