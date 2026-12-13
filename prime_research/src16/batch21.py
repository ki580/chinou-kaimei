import sys,time,platform,hashlib
from plan import pack,read,digest,DATA,ROOT
from packed21 import packed
from index21 import run_case
from query21 import query_test
assert __debug__
base=DATA/'v21'
files=['src/plan.py','src16/fold21.cpp','src16/index21.py','src16/packed21.py','src16/query21.py','src16/batch21.py']
spec=dict(dev=[[7*11*64,32,4,13,[7,11],4,47,3],[7*23*128,32,4,16,[7,23],4,47,3]],
     eval=[[7*11*19*16,16,4,9,[11,19,7],4,41,4],[23*11*64,32,2,11,[23,11],2,61,4],
           [31*19*64,32,4,16,[31,19],4,43,4],[47*11*64,64,8,32,[47,11],8,47,3],
           [71*128,128,16,60,[71],16,67,3],[7*11*23*32,32,4,16,[23,7,11],4,43,4]],
     pdev=[[2,10,13,53,4,13],[37,6,5,33,1,33]],
     peval=[[2,16,21,157,5,110],[2,15,35,101,4,124],[67,9,13,103,1,205],[131,11,17,71,3,57],[2,12,39,173,8,113]])
def manifest():return dict(design=spec,source={f:digest(ROOT/f) for f in files})
if __name__=='__main__':
    stage=sys.argv[1]
    if stage=='freeze':
        path=base/'freeze.json'
        if path.exists():assert read(path)==manifest()
        else:pack(path,manifest())
        sys.exit(0)
    if stage=='eval':assert read(base/'freeze.json')==manifest()
    res=[]
    for i,cfg in enumerate(spec[stage]):
        start=time.perf_counter()
        d,out=run_case(*cfg)
        d['query']=query_test(out,cfg[1]*8,cfg[1])
        d['sha256']=hashlib.sha256(out).hexdigest()
        pack(base/stage/f'index{i}.json',d)
        print(stage,i,d['x'],d['pi'],d['certified'],d['no_cert_4'][:2],round(time.perf_counter()-start,3),flush=True)
        res.append(d)
    par=[packed(*x) for x in spec['p'+stage]]
    pack(base/stage/'packed.json',par)
    print(sum(x['used'] for x in par),sum(x['errors'] for x in par))
