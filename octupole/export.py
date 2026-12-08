"""Export paired staple coefficients with independent numerical and spectral evidence."""
import csv
import gzip
from collections import Counter,defaultdict
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from nuclear_model.impulse import MA
from nuclear_model.spin import projector,joint
from octupole.dense_grid import POINTS,filename
from octupole.integrate import WIDTHS
from octupole.studies import cases

OUT=Path("octupole")
def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))
def writer(stack,name,header):
    path=OUT/name
    f=stack.enter_context(gzip.open(path,"wt",compresslevel=4) if name.endswith(".gz") else path.open("w"))
    w=csv.writer(f,lineterminator="\n")
    w.writerow(header.split())
    return w

def zero_reason(sp,fl,tag,l,sign):
    if tag=="tree" and sign<0:
        return "tree_link_odd_zero"
    if l.channel=="g" and sign<0:
        return "no_odd_constituent_helicity"
    if sp=="gluon" and tag=="cP=+0.000" and l.channel=="h" and l.K==3 and l.n in (4,5):
        return "dirac_angular_selection"
    if fl=="d" and l.id()=="quark.h.33[4]":
        return "axial_pretzelosity_zero"
    return ""

def main():
    floor=defaultdict(float)
    probes={}
    for r in read("floor.csv"):
        key=float(r["xbar"]),float(r["width"]),r["flavor"]
        probes[(*key,float(r["k_GeV"]))]=float(r["f00"])
        floor[key]=max(floor[key],float(r["f00"]))
    for sp in ("gluon","quark"):
        for x,k in POINTS:
            with np.load(filename(sp,x,k)) as data:
                v=data["w"][0,:,:,0]
            for j,width in enumerate(WIDTHS):
                for i,fl in enumerate(("g",) if sp=="gluon" else ("u","d")):
                    key=x,width,fl
                    if (*key,k) in probes:
                        np.testing.assert_allclose(v[j,i],probes[(*key,k)],rtol=1e-12)
                    floor[key]=max(floor[key],v[j,i])
    fractions={}
    for r in read("source_screen.csv"):
        key=float(r["xbar"]),float(r["k_GeV"]),float(r["width"]),r["flavor"],float(r["cP"] or 0),int(r["direction"])
        assert key not in fractions
        fractions[key]=float(r["negative_density_fraction"])
    factors=defaultdict(float)
    for r in read("one_factor.csv"):
        key=float(r["xbar"]),float(r["k_GeV"]),r["flavor"],r["scenario"],r["label"]
        factors[key]=max(factors[key],float(r["abs_difference"]))
    counts=Counter()
    with ExitStack() as stack:
        coeff=writer(stack,"coefficients.csv.gz","xbar xA k_GeV width_GeV flavor Q_GeV scenario label K m n c_n reversal_sign raw_C_future weighted_future weighted_past xA_weighted_future xA_weighted_past numerical_error status resolved numerical_domain_ok density_floor_ok display_ok")
        ratios=writer(stack,"ratios.csv.gz","xbar k_GeV width_GeV flavor scenario label tree_f00 raw_ratio_future raw_ratio_past display_ratio_future display_ratio_past")
        cells=writer(stack,"cells.csv.gz","xbar k_GeV width_GeV flavor scenario link tree_f00 tree_error peak_f00 fit_outside_fraction source_domain source_negative_fraction source_spectral_ok nuclear_min_eigenvalue matrix_error nuclear_spectral_ok")
        for sp in ("gluon","quark"):
            labels,constants,_,design=projector(sp)
            signs=np.array([(-1)**(l.K+(l.channel!="f" and not(sp=="gluon" and l.channel=="h"))) for l in labels])
            for x,k in POINTS:
                with np.load(filename(sp,x,k)) as data:
                    w,frac=data["w"],data["frac"]
                for j,width in enumerate(WIDTHS):
                    for series in zip(*(cases(sp,arr[j]) for arr in w)):
                        fl,tag,v=series[0]
                        cp=float(tag[3:]) if tag.startswith("cP=") else 0.
                        idx=1 if fl=="d" else 0
                        den=w[0,j,idx,0]
                        derr=np.max(abs(w[:,j,idx,0]-den))+96*np.finfo(float).eps*abs(den)
                        peak=floor[x,width,fl]
                        outside=frac[:,j,idx].max() if fl=="g" else np.nan
                        dom=fl!="g" or outside<=.01
                        base=dom and den>8*derr and derr<=.005*den
                        tail=den>=.01*peak
                        vs=np.stack([a[2] for a in series])
                        err=np.max(abs(vs-v),axis=0)
                        if width==.11:
                            err=np.maximum(err,[factors.get((x,k,fl,tag,l.id()),0.) for l in labels])
                        roundoff=96*np.finfo(float).eps*max(abs(den),np.max(abs(v)))
                        err+=roundoff
                        spectral=True
                        for link in (1,-1):
                            direction=0 if tag=="tree" else link
                            neg=fractions[x,k,width,fl,cp,direction]
                            maps=(vs*(signs if link<0 else 1))@design.T
                            mats=joint(maps.reshape(-1,16,4),sp)
                            eig=np.linalg.eigvalsh(mats[0])[0]
                            me=np.linalg.norm(mats[1:]-mats[0],ord=2,axis=(-2,-1)).max()+roundoff
                            cells.writerow((x,k,width,fl,tag,link,den,derr,peak,outside,"pass" if fl=="g" and dom else "fail" if fl=="g" else "native_only",neg,int(neg<=.01),eig,me,int(eig>=-8*me)))
                            spectral &= neg<=.01 and eig>=-8*me
                        for i,l in enumerate(labels):
                            val=v[i]
                            resolved=abs(val)>8*err[i] and err[i]<=.005*abs(val)
                            zero=zero_reason(sp,fl,tag,l,signs[i])
                            if zero and abs(val)>8*err[i]:
                                raise ValueError((fl,tag,l,x,k,val,err[i]))
                            status=zero or ("resolved_tree" if resolved and signs[i]==1 else "resolved_signed" if resolved else "unresolved")
                            eligible=base and (resolved or bool(zero))
                            show=eligible and tail and (tag!="tree" or spectral)
                            past=val*signs[i]
                            coeff.writerow((x,x/7,k,width,fl,1.64 if fl=="g" else np.sqrt(.3),tag,l.id(),l.K,l.m,l.n,constants[i],signs[i],val/(constants[i]*(k/MA)**l.n),val,past,x/7*val,x/7*past,err[i],status,int(resolved),int(eligible),int(tail),int(show)))
                            ratios.writerow((x,k,width,fl,tag,l.id(),den,val/den,past/den,val/den if show else "",past/den if show else ""))
                            counts[fl,tag,width,l.id(),int(signs[i]),status,int(show)]+=1
        cov=writer(stack,"coverage.csv","flavor scenario width_GeV label reversal_sign status display_ok cells")
        for key,num in sorted(counts.items()):
            cov.writerow((*key,num))
    print(len(POINTS),"unique cells per species;",sum(counts.values()),"paired coefficient rows")

if __name__=="__main__":
    main()
