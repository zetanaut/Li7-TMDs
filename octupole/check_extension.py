"""Reproduce benchmark rows, selection rules and complex-density responses."""
import csv
from pathlib import Path

import numpy as np
from sympy import Rational
from central_pauli import CentralPauli
from correlator_foundations import map_matrix
from nuclear_model.spin import operators, projector
from phase2.convolution import Spectator, direct, weighted
from phase2.production import MODEL

ROOT = Path("octupole")
def check_anchors():
    for name in ("benchmark", "coefficients"):
        a, b = [list(csv.DictReader((ROOT / group / (name+".csv")).open()))
                for group in ("benchmarks", "anchors")]
        assert len(a) == len(b)
        for r, s in zip(a,b):
            for key in ("label","scenario","flavor","k_GeV","xbar","zero_reason","numerical_domain_ok","resolved"):
                assert r[key] == s[key]
            err = float(r["numerical_error"]) + float(s["numerical_error"])
            assert abs(float(r["weighted"])-float(s["weighted"])) <= 8*err
            np.testing.assert_allclose(float(s["tree_f00"]), float(r["tree_f00"]),rtol=2e-12)
            np.testing.assert_allclose(float(s["source_outside_fraction"]),float(r["source_outside_fraction"]),rtol=2e-10)
    selected = [r for r in b if r["K"]=="3" and r["numerical_domain_ok"]=="True"]
    for tag,fl,n in [("pauli_plus","g",14),("pauli_minus","g",14),("quark_signed","u",14),("quark_signed","d",13)]:
        counts = {}
        for r in selected:
            if (r["scenario"],r["flavor"])==(tag,fl):
                key = r["xbar"],r["k_GeV"]
                counts[key] = counts.get(key,0) + (r["resolved"]=="True")
        assert len(counts)==7 and set(counts.values())=={n}
    print("2016 anchor rows and seven-cell octupole coverage reproduced")

def phase_tests():
    vec = np.array([1+2j,-.3j,.7-.2j,.3+1j])
    density = np.outer(vec,vec.conj()) / np.vdot(vec,vec)
    coords = np.einsum("ij,cji->c",density,operators()).real
    for species, backend in (("gluon", CentralPauli()),("quark",Spectator("quark",.30))):
        labels, constants, *_ = projector(species)
        sign = np.array([(-1)**(l.K + (l.channel!="f" and not (species=="gluon" and l.channel=="h"))) for l in labels])
        ref = direct(.3,.45,MODEL,backend)
        coefs = weighted(ref,backend.flavors)
        rank = np.array([l.n for l in labels])
        # Two dimensionful reference masses represent the same tensor after C scales as M^n.
        for mass in (Rational(3,2),Rational(13,2)):
            _, design = map_matrix(species,Rational(27,100),Rational(36,100),mass,route="helicity")
            design = np.array(design,float)
            raw = coefs/constants*(float(mass)/.45)**rank
            for link in (-1,1):
                pred = ((raw*(sign if link<0 else 1)) @ design.T).reshape(-1,16,4)
                got = direct(.3,.45,MODEL,backend,angle=np.arctan2(4,3),link=link)
                np.testing.assert_allclose(pred,got,atol=2e-11)
                np.testing.assert_allclose(coords @ pred,coords @ got,atol=2e-11)
    for cp in (0,-.414,-.207,.207,.414):
        a = weighted(direct(.3,.45,MODEL,CentralPauli(cp)),("g",)*4)
        np.testing.assert_allclose(a[3],a[1]+cp*a[2],atol=1e-13)
        for j,l in enumerate(projector("gluon")[0]):
            if l.K==3 and l.channel=="h" and l.n in (4,5):
                assert abs(a[1,j])<1e-13 and abs(a[2,j])>1e-5

def ablate():
    labs=projector("quark")[0]
    j=next(i for i,l in enumerate(labs) if l.id()=="quark.h.33[4]")
    with (ROOT/"ablation.csv").open("w") as f:
        writer=csv.writer(f)
        writer.writerow(["xbar","k_GeV","component","u_weighted","d_weighted"])
        for x,k in ((.12,.16),(.3,.45),(.45,.65)):
            full=weighted(direct(x,k,MODEL,Spectator("quark",.30)),("u","d"))[:,j]
            for component in range(8):
                b=Spectator("quark",.30,component=component)
                v=weighted(direct(x,k,MODEL,b),b.flavors)[:,j]
                writer.writerow([x,k,component,*v])
                assert abs(v[1])<1e-13
                if component==5:
                    assert abs(v[0])>1e-9
                    np.testing.assert_allclose(v,full,atol=1e-13)
                else:
                    assert abs(v[0])<1e-13
    print("BCR08 component 5 alone supplies u h.33[4]; all eight d components vanish")

if __name__=="__main__":
    check_anchors()
    phase_tests()
    ablate()
    print("Mass conventions, complex polarized density, helicity phase and both links pass")
