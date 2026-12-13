"""Chapter 242 exact feasibility. Variant with a wider upper limit."""
from hb19 import run
from pathlib import Path
import json
if __name__=='__main__':
    result=run('10/19')
    print(result)
    assert all(v=='unsat' for v in result.values())
    (Path(__file__).resolve().parents[1]/'checks'/'hb17.json').write_text(json.dumps(result,indent=1)+'\n')
