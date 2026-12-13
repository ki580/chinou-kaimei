"""V28 post hoc. Project each already specified finite distance distribution."""
from batch28 import *
def main():
    args=(pair(),*corrections())
    check()
    for b in BITS:
        d=read(DIR/f'result{b}.json')
        logs=np.load(DIR/f'pred{b}.npz')['ell']
        out={}
        for ell in logs:
            ms=models(ell,*args)
            for n,z,w in moments(ell):
                for m,r in ms.items():
                    u=r.clip(min=0)
                    out.setdefault(m+'_'+n,[]).append((u/u.sum(axis=1,keepdims=True))@z)
        pack(DIR/f'projection{b}.json',{k:complexlist(np.mean(r,axis=0)) for k,r in out.items()})
if __name__=='__main__':main()
