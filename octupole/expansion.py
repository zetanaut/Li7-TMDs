"""Constituent and nuclear spectra at the specified interference strengths."""
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from central_pauli import CentralPauli
from run_extension import Quarks
from recovery.checks import source
from phase2.production import MODEL
from phase2.convolution import direct, ho
from nuclear_model.spin import joint
from octupole.integrate import shells

LAM=(0,.001,.01,.1,.25,.5,1.)
CPS=(-.414,-.207,0,.207,.414)
ROOT=Path("octupole")
ANCHORS=[(.3,.45)]+[(x,k) for x in (.12,.45) for k in (.16,.45,.65)]
def cases(mat,sp):
    if sp=="gluon":
        for cp in CPS:
            yield "g",cp,mat[...,0,:,:],mat[...,1,:,:]-mat[...,0,:,:]+cp*mat[...,2,:,:]
    else:
        for j,fl in enumerate(("u","d")):
            yield fl,None,mat[...,j,:,:],mat[...,j+2,:,:]-mat[...,j,:,:]

def spectrum(tree,odd):
    vals,basis=np.linalg.eigh(tree)
    norm=vals[-1]
    assert vals[0]>=-1e-12*norm
    null=basis[:,vals<1e-12*norm]
    active=basis[:,vals>=1e-12*norm]
    norm2=lambda a: float(np.linalg.norm(a,2)) if a.size else 0.
    evidence=dict(tree_min=vals[0],tree_positive_gap=vals[vals>=1e-12*norm][0],
                  tree_norm=norm,tree_trace=vals.sum(),tree_nullity=null.shape[1],
                  odd_norm_relative=norm2(odd)/norm,
                  null_block_relative=norm2(null.conj().T@odd@null)/norm,
                  null_to_range_relative=norm2(null.conj().T@odd@active)/norm)
    for link in (1,-1):
        for lam in LAM:
            ev=np.linalg.eigvalsh(tree+link*lam*odd)
            neg=ev < -1e-12*norm
            yield dict(evidence,link=link,lambda_odd=lam,scaled_norm_relative=lam*evidence["odd_norm_relative"],
                       min_eigenvalue=ev[0],min_over_tree_trace=ev[0]/vals.sum(),
                       negative_count=int(neg.sum()),negative_trace_fraction=-ev[neg].sum()/vals.sum(),
                       eigenvalues=json.dumps(ev.tolist()),spectral_pass=not neg.any())
def fractions(sp,x,k,b,order):
    """Nuclear-density fraction sampling source matrices with a resolved negative mode."""
    den=np.zeros(len(b.flavors))
    num={}
    for r,xn,z,w,_ in shells(x,k,order,1.3,MODEL):
        op=b(xn,z,MODEL,1)
        mat=source(op,sp=="gluon")
        wp=w*ho(r,.11,True)
        ws=w*ho(r,.11,False)
        # Active proton 1p, paired neutron 2p, two p+n 1s.
        base=abs(op[:,:,0,0])
        den+=(wp+2*ws)@base+(2*wp+2*ws)@base[:,b.swap]
        for fl,cp,t,o in cases(mat,sp):
            i=0 if fl in ("g","u") else 1
            other=b.swap[i]
            vals=np.linalg.eigvalsh(t)
            for link in (1,-1):
                for lam in LAM:
                    ev=np.linalg.eigvalsh(t+link*lam*o) if lam else vals
                    bad=ev[:,0]<-1e-12*np.max(abs(ev),axis=1)
                    density=base[:,i]*bad
                    num[fl,cp,link,lam]=num.get((fl,cp,link,lam),0.)+(wp+2*ws)@density
                    nfl=b.flavors[other]
                    key=nfl,cp,link,lam
                    num[key]=num.get(key,0.)+(2*wp+2*ws)@density
    return {key:value/den[b.flavors.index(key[0])] for key,value in num.items()}

def task(job):
    sp,x,k=job
    b=CentralPauli() if sp=="gluon" else Quarks()
    mat=joint(direct(x,k,MODEL,b,(36,24,24)),sp)
    frac=fractions(sp,x,k,b,(26,18,16))
    rows=[]
    for fl,cp,t,o in cases(mat,sp):
        for e in spectrum(t,o):
            f=frac[fl,cp,e["link"],e["lambda_odd"]]
            rows.append(dict(level="nuclear",flavor=fl,cP=cp,x=x,k=k,**e,
                             source_negative_density_fraction=f,source_spectral_pass=f<=.01))
    return rows

def save(name,rows):
    with (ROOT/name).open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def main():
    rows=[]
    for sp,b in (("gluon",CentralPauli()),("quark",Quarks())):
        for x in (.05,.1,.3,.45,.6):
            for k in (.1,.3,.45,.65,.8):
                mat=source(b(np.array([x]),np.array([complex(k)]),MODEL,1)[0],sp=="gluon")
                for fl,cp,t,o in cases(mat,sp):
                    for e in spectrum(t,o):
                        rows.append(dict(level="constituent",flavor=fl,cP=cp,x=x,k=k,**e,
                                         source_negative_density_fraction=float(not e["spectral_pass"]),
                                         source_spectral_pass=e["spectral_pass"]))
    save("constituent_spectra.csv",rows)
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=[r for g in pool.map(task,[(sp,*p) for sp in ("gluon","quark") for p in ANCHORS]) for r in g]
    save("nuclear_spectra.csv",rows)
    print(len(rows),"nuclear spectra; constituent and nuclear tree checks passed")

if __name__=="__main__":
    main()
