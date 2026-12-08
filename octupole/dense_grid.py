"""Direct quadrature of all nuclear response components, with restartable point files."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
import numpy as np
from central_pauli import CentralPauli
from run_extension import Quarks
from nuclear_model.spin import projector
from phase2.production import MODEL
from phase2.convolution import direct, weighted
from octupole.integrate import WIDTHS, fold

OUT=Path("octupole/grid")
FIX_X=(.12,.30,.45)
FIX_K=(.16,.45,.65)
XS=np.unique(np.round(np.r_[np.linspace(.05,.45,81),FIX_X],10))
KS=np.unique(np.round(np.r_[np.linspace(.002,1.,81),FIX_K],10))
BASE=((36,24,24),1.3,.85,48,24)
REF1=((44,30,32),1.3,.85,72,40)
REF2=((36,24,24),1.55,1.1,72,40)
POINTS=sorted(set((x,k) for x in FIX_X for k in KS)|set((x,k) for x in XS for k in FIX_K))
def backend(sp,mass,loop):
    return CentralPauli(mass_order=mass,loop_order=loop) if sp=="gluon" else Quarks()

def compute(sp,x,k,setting,widths=WIDTHS):
    order,rm,cut,mass,loop=setting
    b=backend(sp,mass,loop)
    res,frac=fold(x,k,b,order,rm,replace(MODEL,cutoff=cut),widths)
    return np.stack([weighted(a,b.flavors) for a in res]),frac,res

def filename(sp,x,k):
    return OUT/f"{sp}_{x:.8f}_{k:.8f}.npz"

def task(job):
    sp,x,k=job
    path=filename(*job)
    if path.exists():
        with np.load(path) as data:
            assert data["w"].shape==(3,3,4,32)
        return
    data=[compute(sp,x,k,s)[:2] for s in (BASE,REF1,REF2)]
    w,frac=map(np.stack,zip(*data))
    temp=path.with_suffix(".part.npz")
    np.savez_compressed(temp,w=w,frac=frac)
    temp.replace(path)

def verify_fold():
    for sp in ("quark","gluon"):
        w,frac,response=compute(sp,.3,.45,BASE)
        b=backend(sp,48,24)
        for j,width in enumerate(WIDTHS):
            m=replace(MODEL,ass=width,ap=width)
            expected=direct(.3,.45,m,b,BASE[0])
            np.testing.assert_allclose(response[j],expected,atol=4e-13,rtol=2e-12)
        assert len(projector(sp)[0])==32
    print("Three-width direct fold matches original convolution",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    verify_fold()
    jobs=[(sp,x,k) for x,k in POINTS for sp in ("quark","gluon")]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,_ in enumerate(pool.map(task,jobs),1):
            if i%40==0 or i==len(jobs):
                print(i,"/",len(jobs),flush=True)

if __name__=="__main__":
    main()
