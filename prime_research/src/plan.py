"""Deterministic sample schedule. Do not use evaluation examples for tuning."""
from math import log, ceil, floor
import hashlib, json, time, gzip, platform, os, sys
from pathlib import Path
from random import Random
from core import v_product

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
DEV={
    'forward':[(18,4000),(26,4000),(34,4000),(44,4000),(54,4000),(60,4000),(82,2500)],
    'mask':[(18,150),(34,100),(60,100),(82,60),(113,40),(180,30),(300,25),(560,16)],
    'gaps':[(18,150),(34,100),(60,100),(82,30)],
    'independent':[(14,80),(18,60),(24,40),(28,30)],
}
EVAL={
    'forward':[(23,80000),(31,80000),(41,80000),(51,80000),(62,80000),(95,40000),(127,40000),(191,24000)],
    'mask':[(23,2000),(41,2000),(62,1500),(95,1200),(127,1000),(191,800),(255,500),(383,400),(511,300),(767,160),(1023,100)],
    'gaps':[(23,1200),(31,1200),(41,1200),(51,1200),(62,1200),(95,300),(127,160)],
    'independent':[(19,500),(20,500),(21,400),(31,160),(36,50)],
}
def schedule(stage,world):
    if stage not in ('dev','eval'): raise ValueError(stage)
    if world in ('channels','phases'): world='mask'
    if world=='queries':
        return DEV["gaps"] if stage=="dev" else EVAL["gaps"]+[(191,300),(255,160),(383,80)]
    return (DEV if stage=="dev" else EVAL)[world]

def randgen(stage,world,b,stream=0):
    s=f"phase-study-2026-v1/{world}/{stage}/{b}/{stream}"
    return Random(int.from_bytes(hashlib.sha256(s.encode('ascii')).digest(),'big'))

def params(b):
    L=b*log(2)
    ell=log(L)
    z=int(L*L)
    V=v_product(z)
    H=round(2/V)
    # A simple finite adjustment integrates the prime density on [2^b,2^(b+1)).
    rate=sum(1/(L+log(1+(i+.5)/512)) for i in range(512))/512
    return dict(b=b,L=L,ell=ell,z=z,V=V,H=H,q=1/(V*L),rate=rate,theta=rate/V,
                maskH=ceil(10*L*ell*ell),gapK=ceil(2.2*L*ell)+1,indK=ceil(5*L*ell)+1)

def pack(path,obj):
    path=Path(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("w",encoding="utf-8",newline='\n') as f:
        json.dump(obj,f,indent=2,ensure_ascii=False,allow_nan=False)
        f.write('\n')

def emit(path,rows):
    path=Path(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('wb') as f:
        with gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0,compresslevel=5) as g:
            for row in rows:
                g.write((json.dumps(row,separators=(',',':'),ensure_ascii=True)+'\n').encode('ascii'))

def load_rows(path):
    with gzip.open(path,mode='rt',encoding='ascii') as f:
        for line in f:
            yield json.loads(line)

def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))

def digest(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def dest(stage,world,b):
    p=DATA/stage/world/str(b)
    p.mkdir(parents=True,exist_ok=True)
    return p

class Journal:
    def __init__(self,folder):
        self.folder=folder
        self.info={}
        self.t=time.perf_counter()
        self.c=time.process_time()
    def step(self,name,outputs):
        record=dict(elapsed_s=time.perf_counter()-self.t,cpu_s=time.process_time()-self.c)
        record['out']={f:dict(bytes=(self.folder/f).stat().st_size,sha256=digest(self.folder/f)) for f in outputs}
        self.info[name]=record
        self.t=time.perf_counter()
        self.c=time.process_time()
        pack(self.folder/'timing.json',dict(platform=platform.platform(),python=sys.version,steps=self.info))

def check_eval(stage,world=None):
    if stage!='eval': return
    manifest=read(DATA/'freeze.json')
    for key,want in manifest['sha256'].items():
        if digest(ROOT/key)!=want: raise RuntimeError('precommit mismatch '+key)
    if manifest['eval']!=json.loads(json.dumps(EVAL)): raise RuntimeError('schedule mismatch')
