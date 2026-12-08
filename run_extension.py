"""Direct nuclear convolution; run from repository root with PYTHONPATH=src:."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,csv
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
import numpy as np
from central_pauli import CentralPauli
from phase2.convolution import direct,weighted,Spectator
from phase2.production import MODEL
from nuclear_model.spin import projector
from nuclear_model.impulse import MA

class Quarks:
    flavors=('u','d','u','d');swap=[1,0,3,2]
    def __call__(self,x,z,model,link):
        return np.concatenate((Spectator('quark',0.)(x,z,model,link),Spectator('quark',.30)(x,z,model,link)),axis=1)

def calc(job):
    sp,x,k=job;a=CentralPauli() if sp=='gluon' else Quarks();b=CentralPauli(mass_order=72,loop_order=40) if sp=='gluon' else a
    def w(m,b,o,rm):return weighted(direct(x,k,m,b,o,rm),a.flavors)
    refs=[w(MODEL,a,(36,24,24),1.3),w(MODEL,b,(44,30,32),1.3),w(replace(MODEL,cutoff=1.1),b,(36,24,24),1.55)]
    def cases(W):
        if sp=='gluon':return [W[0],W[1],W[1]-.414*W[2],W[3],W[2]]
        return list(W)
    names=['restricted_tree','restricted_signed','pauli_minus','pauli_plus','pauli_unit_only'] if sp=='gluon' else ['quark_tree']*2+['quark_signed']*2
    # The isolated Pauli correction has no f00, hence undefined audit fractions.
    with np.errstate(divide="ignore",invalid="ignore"):
        _,frac=direct(x,k,MODEL,a,(26,18,16),audit=True)
    labels,constants,_,_=projector(sp);rows=[]
    for j,(name,v,v2,v3) in enumerate(zip(names,*map(cases,refs))):
        idx=0 if sp=='gluon' else j%2;den=refs[0][idx,0];de=max(abs(den-W[idx,0]) for W in refs[1:])+96*np.finfo(float).eps*abs(den)
        for i,l in enumerate(labels):
            err=max(abs(v[i]-v2[i]),abs(v[i]-v3[i]))+96*np.finfo(float).eps*max(abs(v).max(),abs(den));resolved=abs(v[i])>8*err and err<=.005*abs(v[i]);zero=''
            if l.K==3:
                if sp=='gluon' and l.channel!='g' and name=='restricted_tree':zero='tree_link_odd_absent'
                if sp=='gluon' and l.channel=='h' and l.n in (4,5) and name=='restricted_signed':zero='restricted_angular_selection'
                if sp=='quark' and name=='quark_tree' and l.channel=='f':zero='tree_link_odd_absent'
                if sp=='quark' and idx==1 and l.channel=='h' and l.m==3 and l.n==4:zero='axial_spectator_pretzelosity_zero'
            if zero and abs(v[i])>8*err:raise RuntimeError(('unexpected nonzero',name,l,v[i],err))
            outfit=frac[1,idx] if sp=='gluon' else float('nan');domain=sp=='quark' or outfit<=.01
            rows.append(dict(species=sp,scenario=name,flavor=a.flavors[idx],xbar=x,xA=x/7,k_GeV=k,label=l.id(),K=l.K,m=l.m,n=l.n,weighted=v[i],raw_C=v[i]/(constants[i]*(k/MA)**l.n),numerical_error=err,tree_f00=den,tree_f00_error=de,ratio=v[i]/den,source_outside_fraction=outfit,source_domain_ok=domain,resolved=resolved,zero_reason=zero,numerical_domain_ok=(resolved or bool(zero)) and domain and den>8*de))
    return rows

def source_diag():
    b=CentralPauli();from recovery.checks import source
    rows=[]
    for x in (.05,.1,.3,.45,.6):
        for k in (.1,.3,.45,.65,.8):
            mat=source(b(np.array([x]),np.array([k+0j]),MODEL,1)[0],True);m0=mat[0]
            for cp in (-.414,0.,.414):
                odd=mat[1]-m0+cp*mat[2]
                for lam in (0.,.25,.5,1.):
                    eig=np.linalg.eigvalsh(m0+lam*odd)
                    rows.append(dict(xN=x,k=k,cP=cp,lambda_odd=lam,min_eig=eig[0],max_eig=eig[-1],odd_norm_over_tree_norm=np.linalg.norm(odd,2)/np.linalg.norm(m0,2),min_eig_over_tree_trace=eig[0]/np.trace(m0).real))
    return rows

def write(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='results/octupole_completion');p.add_argument('--workers',type=int,default=3);p.add_argument('--points',type=int,default=81);p.add_argument('--anchors-only',action='store_true');args=p.parse_args();out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    ks=np.unique(np.r_[np.linspace(.02,1.,args.points),.45]);jobs=[(s,.3,float(k)) for s in ('gluon','quark') for k in ks] if not args.anchors_only else [(s,.3,.45) for s in ('gluon','quark')]
    jobs+= [(s,x,k) for s in ('gluon','quark') for x in (.12,.45) for k in (.16,.45,.65)]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:rows=[v for r in ex.map(calc,jobs) for v in r]
    write(out/'coefficients.csv',rows);write(out/'benchmark.csv',[r for r in rows if r['xbar']==.3 and r['k_GeV']==.45 and r['K']==3]);write(out/'source_diagnostics.csv',source_diag())
    print(f'{len(jobs)} kinematic evaluations, 3 integration settings, {len(rows)} coefficient rows')
