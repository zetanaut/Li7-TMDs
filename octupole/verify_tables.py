"""Read back the deliverables and check screens, normalizations and anchor agreement."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import numpy as np
from octupole.dense_grid import POINTS,XS,KS,FIX_X,FIX_K
from nuclear_model.impulse import MA
from nuclear_model.spin import projector

ROOT=Path("octupole")
def main():
    scenarios={"restricted_tree":"tree","restricted_signed":"cP=+0.000","pauli_plus":"cP=+0.414",
               "pauli_minus":"cP=-0.414","quark_tree":"tree","quark_signed":"signed"}
    anchors={}
    with (ROOT/"anchors/coefficients.csv").open() as f:
        for r in csv.DictReader(f):
            if r["scenario"] in scenarios:
                key=float(r["xbar"]),float(r["k_GeV"]),r["flavor"],scenarios[r["scenario"]],r["label"]
                anchors[key]=r
    checked=0
    groups=Counter()
    status=Counter()
    benchmark=[]
    with gzip.open(ROOT/"coefficients.csv.gz","rt") as f,gzip.open(ROOT/"ratios.csv.gz","rt") as g:
        for r,ratio in zip(csv.DictReader(f),csv.DictReader(g),strict=True):
            x,k,fl,tag,lab=float(r["xbar"]),float(r["k_GeV"]),r["flavor"],r["scenario"],r["label"]
            key=x,k,fl,tag,lab
            for col in ("xbar","k_GeV","flavor","scenario","label","width_GeV"):
                assert r[col]==ratio[col]
            width=float(r["width_GeV"])
            w,wp,err=float(r["weighted_future"]),float(r["weighted_past"]),float(r["numerical_error"])
            assert np.isfinite(w) and np.isfinite(err) and err>0
            assert wp==w*int(r["reversal_sign"])
            assert abs(float(r["xA_weighted_future"])-w*x/7)<=1e-14*abs(w)
            from_raw=float(r["raw_C_future"])*float(r["c_n"])*(k/MA)**int(r["n"])
            assert abs(from_raw-w)<=1e-14*abs(w)
            assert bool(ratio["display_ratio_future"])==(r["display_ok"]=="1")
            if r["resolved"]=="1":
                assert abs(w)>8*err and err<=.005*abs(w)
            if r["display_ok"]=="1":
                assert r["density_floor_ok"]==r["numerical_domain_ok"]=="1"
            if width==.11 and key in anchors:
                a=anchors[key]
                assert abs(w-float(a["weighted"]))<=8*(err+float(a["numerical_error"]))
                if r["K"]=="3" and tag in ("signed","cP=+0.414","cP=-0.414"):
                    assert r["numerical_domain_ok"]=="1"
                checked+=1
            if width==.11 and (x,k)==(.3,.45) and r["K"]=="3":
                benchmark.append(dict(r,ratio_to_tree=ratio["raw_ratio_future"]))
            groups[x,k,width,fl,tag]+=1
            if width==.11 and r["K"]=="3":
                status[fl,tag,r["status"],r["display_ok"]]+=1
    assert checked==len(anchors)
    assert set(groups.values())=={32}
    assert len(groups)==len(POINTS)*3*10
    for x in FIX_X:
        assert len({k for a,k in POINTS if a==x})==len(KS)
    for k in FIX_K:
        assert len({x for x,b in POINTS if b==k})==len(XS)
    with (ROOT/"benchmark_dense.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=benchmark[0])
        writer.writeheader()
        writer.writerows(benchmark)
    with (ROOT/"source_screen.csv").open() as f:
        fractions={(float(r["xbar"]),float(r["k_GeV"]),r["flavor"],float(r["cP"] or 0),int(r["direction"])):float(r["negative_density_fraction"])
                  for r in csv.DictReader(f) if float(r["width"])==.11}
    max_fraction_error=0
    with (ROOT/"nuclear_spectra.csv").open() as f:
        for r in csv.DictReader(f):
            if float(r["lambda_odd"]) in (0,1):
                sign=int(r["link"])*int(float(r["lambda_odd"]))
                key=float(r["x"]),float(r["k"]),r["flavor"],float(r["cP"] or 0),sign
                delta=abs(float(r["source_negative_density_fraction"])-fractions[key])
                max_fraction_error=max(max_fraction_error,delta)
    assert max_fraction_error<1e-10
    result=dict(paired_rows=sum(groups.values()),anchor_rows_verified=checked,unique_kinematic_cells=len(POINTS),
                direct_k_slice_points=len(KS),direct_x_slice_points=len(XS),max_fraction_disagreement=max_fraction_error,
                central_octupole_counts=[dict(flavor=k[0],scenario=k[1],status=k[2],display_ok=int(k[3]),count=v)
                                         for k,v in sorted(status.items())])
    (ROOT/"table_validation.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Verified",result["paired_rows"],"paired rows;",checked,"dense/anchor overlaps; maximum source fraction discrepancy",max_fraction_error)
if __name__=="__main__":
    main()
