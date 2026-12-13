"""Exact case split for Chapter 241; uses the same output in Chapter 237's notation."""
from hb import covered,R
from pathlib import Path
import json
def short(s,x,e,t,b):
    s.add(t <= e/10, b[0]>R(1)/7)
def run(hi="11/21"):
    return {m:covered(m,hi=hi,cap="1/7",extra=short) for m in range(2,7)}
if __name__=='__main__':
    result=run()
    print(result)
    assert all(v=='unsat' for v in result.values())
    (Path(__file__).resolve().parents[1]/'checks'/'hb19.json').write_text(json.dumps(result,indent=1)+'\n')
