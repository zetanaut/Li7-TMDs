"""Minimal JAM grid with independent quadrature changes and fixed-denominator replicas."""
import argparse
from dataclasses import replace
from pathlib import Path
import json
import numpy as np
from nuclear_model.impulse import Model, project
from nuclear_model.inputs import JamGrid, Q0
from nuclear_model.spin import joint,projector
from .minimal import run

OUT=Path('results/phase2')
CFG=json.loads(Path('nuclear_model/config.json').read_text())
MODEL=Model(**CFG['reference'])
XS=np.unique(CFG['xbar']+[.09,.16,.25,.35,.40,.50,.55])
KS=np.unique(CFG['k_GeV']+[.12,.30,.40,.70,.90])
def mineig(source,flavors):
    return np.stack([np.linalg.eigvalsh(joint(source[:,i],'gluon' if f=='g' else 'quark'))[:,0]
                     for i,f in enumerate(flavors)],axis=-1)

def build(repo):
    central=JamGrid(repo)
    pdf=JamGrid(repo,range(96))
    prior=json.loads(Path('results/nuclear_model/distributions/manifest.json').read_text())['data_sha256']
    from nuclear_model.produce import digest
    assert all(digest(repo/name)==sha for name,sha in prior.items())
    batched=OUT/'jam'
    batched.mkdir(exist_ok=True,parents=True)
    for x in XS:
        path=batched/f'x{x:.3f}.npz'
        if path.exists():continue
        data=[]
        for k in KS:
            ref,signed=run(x,k,MODEL,pdf)
            w=project(ref)
            diffs=[];matdiff=[]
            for m,o in [(MODEL,(32,20)),(MODEL,(64,12)),(replace(MODEL,cutoff=1.1),(64,20))]:
                alt,_=run(x,k,m,central,o)
                diffs.append(abs(w[0]-project(alt)[0]))
                delta=alt-ref[:1]
                matdiff.append([np.linalg.norm(joint(delta[0,i],'gluon' if f=='g' else 'quark'),2)
                                for i,f in enumerate(pdf.flavors)])
            ro=96*np.finfo(float).eps*np.max(abs(ref[0]),axis=(1,2))
            err=np.max(diffs,axis=0)+ro[:,None]
            matrix_err=np.max(matdiff,axis=0)+ro
            eig=mineig(ref,pdf.flavors)
            valid=(signed<=.01)&(eig>=-8*matrix_err)&(w[:,:,0]>8*err[:,0])
            data.append((w[0],err,eig[0],matrix_err,signed[0],valid[0],
                         w[1:,:,0],w[1:,:,18],signed[1:],valid[1:]))
        names=('weighted','error','min_eigenvalue','matrix_error','signed_fraction','denom_valid',
               'replica_f00','replica_g30','replica_signed_fraction','replica_denom_valid')
        temp=path.with_suffix('.part.npz')
        np.savez_compressed(temp,**dict(zip(names,map(np.stack,zip(*data)))),k=KS,xbar=x,x_A=x/7,
                            flavors=pdf.flavors,Q_GeV=Q0,model='minimal_JAM22',link='[+] or [+,+]')
        temp.rename(path)
        print(path,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jam-repo',required=True,type=Path)
    build(p.parse_args().jam_repo)
