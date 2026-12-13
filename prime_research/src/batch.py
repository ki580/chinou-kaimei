"""One process per experiment, no shared data between jobs.
python src/batch.py dev   then   python src/freeze.py   then   python src/batch.py eval
The model built from the dev set is required. Repeats overwrite prior outputs.
"""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from plan import *

WORLDS=('gaps','independent','forward','mask','phases','channels','queries')
PROGRAMS=dict(zip(WORLDS,('gaps','independent','forward','masks','phases','channels','queries'),strict=True))

def execute(world):
    path=ROOT/'logs'/f'{stage}_{world}.txt'
    with path.open('w',encoding='utf-8') as log:
        cmd=[sys.executable,'-u',str(ROOT/'src'/(PROGRAMS[world]+'.py')),stage]
        p=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError(f"{world} failed. See {path}.")
    print("done",world,flush=True)

if __name__=='__main__':
    stage=sys.argv[1]
    if stage not in ('dev','eval'): raise ValueError
    (ROOT/'logs').mkdir(exist_ok=True)
    check_eval(stage)
    selected=sys.argv[2:] or WORLDS
    t=time.perf_counter()
    print('running',stage,selected)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(execute,selected))
    if stage=='dev' and 'forward' in selected:
        subprocess.run([sys.executable,str(ROOT/'src'/'forward.py'),'train'],check=True)
    print("complete",stage,round(time.perf_counter()-t,2))
