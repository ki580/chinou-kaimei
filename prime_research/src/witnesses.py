"""Finite witnesses of both successes and failures. No evaluation examples."""
from plan import *
from core import *
from masks import threshold
from gaps import consecutive
from phases import pulse_world
from lattice import two_roots_demo, verify_certificate
from channels import factor_stream, channel_reader

def gap_witnesses(b=16):
    lo=1<<b
    hi=lo*2
    z=int((log(lo))**2)
    primes=primes_le(hi+2048)
    indices=[i for i,p in enumerate(primes) if lo<=p<hi]
    groups={}
    out={}
    for k in range(1,24):
        groups={}
        for i in indices:
            past=primes[i-k:i+1]
            S=tuple(y-x for x,y in zip(past,past[1:]))
            groups.setdefault(S,[]).append((primes[i],tuple(v-primes[i] for v in primes[i+1:i+4])))
        for S,V in groups.items():
            if len(V)!=2: continue
            d=next((i for i,(a,c) in enumerate(zip(V[0][1],V[1][1])) if a!=c),3)
            if str(d) not in out or len(S)>len(out[str(d)]["gaps"]):
                info=predict_gaps(lo,hi,S,z,max(1,d))
                longer=predict_gaps(lo,hi,S,z,d+1) if d<3 else None
                if info["origins"]!=[x for x,_ in V] or (longer and longer["forecast"] is not None):
                    raise ArithmeticError("invalid consensus witness")
                if d and info['forecast']!=V[0][1][:d]: raise ArithmeticError
                out[str(d)]=dict(gaps=S,verified_by_full_interval=V,solver=info,one_more=longer)
    return dict(lo=lo,hi=hi,z=z,common_future=out)

def mask_witnesses(b=16):
    X=1<<b
    par=params(b)
    H,z=par["H"],par["z"]
    groups={}
    out={}
    for x in range(X,2*X):
        a=past_offsets(x,H,z)
        f=future_candidates(x,H,z)
        g=next_exact(x,1)[0]
        key=(tuple(a),tuple(f))
        if 1< len(f) and g<=H:
            if key in groups and groups[key][1]!=g and 'ambiguous' not in out:
                y,d=groups[key]
                out['ambiguous']=dict(past=a,survivors=f,truth=[[y,d],[x,g]],
                    actual=[[i,future_exact(i,H)] for i in (y,x)])
            if 'first_wrong' not in out and g!=f[0]:
                val=x+f[0]
                factor=next(p for p in primes_le(isqrt(val)) if val%p==0)
                out['first_wrong']=dict(x=x,survivors=f,g=g,factors=[factor,val//factor])
            groups[key]=[x,g]
        if len(out)==2: break
    x=X+173
    s=past_offsets(x,par['maskH'],z)
    k,h,C=threshold(s,z,X,par["L"])
    out["long"]=dict(x=x,H=h,survivors=s[:k],used=C.used,product=C.modulus,
        recovered=C.unique(X,X*2),future=next_exact(x,3))
    stream=factor_stream(x,h,z)
    out["same_world"]=dict(channels={str(r):channel_reader(stream,X,X,r) for r in (1,2,3,0)},
                          stream=stream[:50])
    return dict(X=X,z=z,H=H,**out)

def make():
    a,b=pulse_world(100)
    demo=two_roots_demo()
    assert verify_certificate(demo["cert"],demo["constraints"],demo["lo"],demo["hi"])
    return dict(gaps=gap_witnesses(),binary=mask_witnesses(),pulse=dict(births=a,intensity=b),synthetic=demo)

if __name__=="__main__":
    d=make()
    pack(DATA/'witnesses.json',d)
    print('lengths by shared future',[(k,len(v["gaps"])) for k,v in d["gaps"]["common_future"].items()])
    print(d['binary']['ambiguous'],d['binary']['first_wrong'])
    print(d['binary']['long'],d['binary']['same_world']['channels'])
