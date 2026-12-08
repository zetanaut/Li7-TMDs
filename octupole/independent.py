"""Archive joint matrices, compare sign reversal away from anchors, and integrate lab k."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from octupole.expansion import ANCHORS,cases
from octupole.dense_grid import backend
from run_extension import Quarks
from central_pauli import CentralPauli
from nuclear_model.spin import joint,projector
from recovery.checks import source
from phase2.convolution import direct,weighted
from phase2.production import MODEL

OUT=Path("octupole")
def main():
    saved={}
    checks=[]
    for sp in ("gluon","quark"):
        b=backend(sp,48,24)
        signs=np.array([(-1)**(l.K+(l.channel!="f" and not(sp=="gluon" and l.channel=="h"))) for l in projector(sp)[0]])
        for x in (.05,.1,.3,.45,.6):
            for k in (.1,.3,.45,.65,.8):
                op=b(np.array([x]),np.array([complex(k)]),MODEL,1)[0]
                saved[f"source_{sp}_{x}_{k}"]=source(op,sp=="gluon")
        for x,k in ANCHORS:
            saved[f"nuclear_{sp}_{x}_{k}"]=joint(direct(x,k,MODEL,b,(36,24,24)),sp)
        for x,k in ((.05,.65),(.12,.002),(.45,.998),(.285,.16)):
            wp,wm=[weighted(direct(x,k,MODEL,b,(36,24,24),link=link),b.flavors) for link in (1,-1)]
            residual=np.max(abs(wp*signs-wm))/np.max(abs(wp))
            checks.append((sp,x,k,residual))
            assert residual<1e-12
    np.savez_compressed(OUT/"joint_matrices.npz",**saved)
    (OUT/"direct_reversal.json").write_text(json.dumps(checks,indent=2)+"\n")
    # Independent lab-frame integration of the signed rank-zero coefficient.
    # The integrand changes sign as k varies. Keep separate positive and negative areas.
    idx=next(i for i,l in enumerate(projector("gluon")[0]) if l.id()=="gluon.h.32[0]")
    with (OUT/"lab_integral.csv").open("w") as f:
        writer=csv.writer(f)
        writer.writerow("xbar order cP net positive_area negative_area relative_cancellation".split())
        for n in (24,40):
            a,w=roots_legendre(n)
            u=(a+1)/2
            k=.45*u/(1-u)
            weight=np.pi*k*w*.45/(1-u)**2
            parts=[]
            for q in k:
                v=weighted(direct(.3,q,MODEL,CentralPauli(),(32,20,20)),("g",)*4)
                parts.append(v[:,idx])
            v=np.array(parts)
            for cp in (-.414,0,.414):
                dw=weight*(v[:,1]+cp*v[:,2])
                pos=dw[dw>0].sum()
                neg=dw[dw<0].sum()
                residual=abs(dw.sum())/(pos-neg)
                writer.writerow((.3,n,cp,dw.sum(),pos,neg,residual))
                if n==40:
                    assert residual<2e-6,(cp,residual)
    print("Archived tree and interference matrices, off-anchor reversal and unshifted transverse integral passed")

if __name__=="__main__":
    main()
