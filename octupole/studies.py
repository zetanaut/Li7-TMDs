"""Independent convergence changes, collinear integration and canonical moment replay."""
import csv
from dataclasses import replace
from pathlib import Path
import tempfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import roots_legendre

from central_pauli import CentralPauli
from nuclear_model.spin import projector
from octupole.dense_grid import BASE,compute
from phase2.production import MODEL
from final_model import moments

OUT=Path("octupole")
def cases(sp,w):
    if sp=="gluon":
        yield "g","tree",w[0]
        for c in (-.414,-.207,0,.207,.414):
            yield "g",f"cP={c:+.3f}",w[1]+c*w[2]
    else:
        for j in range(4):
            yield ("u","d")[j%2],("tree" if j<2 else "signed"),w[j]

def changes(job):
    sp,x,k=job
    changes={"radial":((52,24,24),*BASE[1:]),"polar":((36,40,24),*BASE[1:]),
             "azimuth":((36,24,48),*BASE[1:]),"rmax":(BASE[0],1.55,*BASE[2:]),
             "longitudinal":(*BASE[:2],1.1,*BASE[3:])}
    if sp=="gluon":
        changes.update(mass=(*BASE[:3],96,24),feynman=(*BASE[:4],64))
    ref=compute(sp,x,k,BASE,(.11,))[0][0]
    result=[]
    for name,setting in changes.items():
        alt=compute(sp,x,k,setting,(.11,))[0][0]
        for (fl,tag,w),(_,_,w2) in zip(cases(sp,ref),cases(sp,alt)):
            for l,a,b in zip(projector(sp)[0],w,w2):
                result.append((sp,x,k,fl,tag,l.id(),name,a,b,abs(b-a)))
    return result

def shifted():
    # At each nuclear momentum the translation has unit Jacobian. The odd
    # target-spin tensor is linear in its three Pauli-spin columns. Integrate
    # every such column before multiplying by the nuclear density.
    rows=[]
    for x in (.05,.12,.30,.45,.65):
        for n in (24,48):
            t,w=roots_legendre(n)
            u=(1+t)/2
            t=u/(1-u)
            wt=np.pi*w/(2*(1-u)**2)
            ph=.217+2*np.pi*np.arange(n)/n
            z=(np.sqrt(t[:,None])*np.exp(1j*ph)).ravel()
            op=CentralPauli()(np.full(z.size,x),z,MODEL,1)
            for cp in (-.414,0,.414):
                odd=op[:,1]-op[:,0]+cp*op[:,2]
                h=(odd[:,2,1:]+1j*odd[:,3,1:]).reshape(n,n,3)
                avg=h.mean(axis=1)
                val=wt@avg
                scale=wt@np.abs(h).mean(axis=1)
                rel=np.max(np.abs(val))/scale.max()
                rows.append((x,n,cp,*val.real,*val.imag,scale.max(),rel))
                assert rel<1e-12
    with (OUT/"shifted_integral.csv").open("w") as f:
        writer=csv.writer(f)
        writer.writerow("xN order cP Re_x Re_y Re_z Im_x Im_y Im_z absolute_scale relative_residual".split())
        writer.writerows(rows)

def main():
    shifted()
    # Recompute native moments in an isolated output path.
    with tempfile.TemporaryDirectory() as d:
        from final_model import tables
        moments.OUT=tables.OUT=Path(d)
        moments.main()
        for name in ("identities.json","native_moments.csv"):
            fresh=Path(d)/name
            prior=Path("results/final_model")/name
            if name.endswith(".csv"):
                get=lambda p: list(csv.DictReader(p.open()))
                for a,b in zip(get(fresh),get(prior),strict=True):
                    for key in a:
                        if key in ("flavor","channel"):
                            assert a[key]==b[key]
                        else:
                            np.testing.assert_allclose(float(a[key]),float(b[key]),atol=1e-12)
            else:
                import json
                assert json.loads(fresh.read_text())==json.loads(prior.read_text())
            (OUT/("replayed_"+name)).write_bytes(fresh.read_bytes())
    jobs=[(sp,x,k) for sp in ("gluon","quark") for x,k in ((.12,.16),(.30,.45),(.45,.65))]
    with (OUT/"one_factor.csv").open("w") as f,ProcessPoolExecutor(max_workers=2) as pool:
        writer=csv.writer(f)
        writer.writerow("species xbar k_GeV flavor scenario label varied baseline alternative abs_difference".split())
        for rows in pool.map(changes,jobs):
            writer.writerows(rows)
    print("Shifted integral, canonical moment replay, and separate quadrature variations complete")

if __name__=="__main__":
    main()
