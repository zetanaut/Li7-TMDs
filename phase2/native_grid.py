"""Resumable native-scale pilot. Each file represents one backend and nuclear x."""
from dataclasses import replace
import numpy as np
from nuclear_model.spin import joint,projector
from .convolution import Spectator,direct,weighted
from .production import MODEL,OUT

def build():
    folder=OUT/'native'
    folder.mkdir(parents=True,exist_ok=True)
    for tag,sp,alpha in [('BCR08','quark',.3),('PVGlue20','gluon',0.),('BCR08_tree','quark',0.)]:
        b=Spectator(sp,alpha)
        for x in [.05,.12,.20,.30,.45,.60]:
            path=folder/f'{tag}_x{x:.2f}.npz'
            if path.exists():continue
            record=[]
            ks=[.02,.16,.25,.45,.65,.80,1.]
            for k in ks:
                def calc(order=(36,24,24),rm=1.30,cut=.85,backend=b):
                    return direct(x,k,replace(MODEL,cutoff=cut),backend,order,rm)
                ref=calc()
                w=weighted(ref,b.flavors)
                variations=[calc(order) for order in [(26,24,24),(36,16,24),(36,24,16)]]
                variations.extend([calc(rm=1.55),calc(cut=1.1)])
                if sp=='gluon':variations.append(calc(backend=Spectator(sp,alpha,72)))
                err=np.max([abs(weighted(v,b.flavors)-w) for v in variations],axis=0)
                eig=np.array([np.linalg.eigvalsh(joint(v,sp))[0] for v in ref])
                materr=np.max([[np.linalg.norm(joint(a-r,sp),2) for a,r in zip(v,ref)] for v in variations],axis=0)
                roundoff=np.max(abs(ref),axis=(1,2))*96*np.finfo(float).eps
                _,fractions=direct(x,k,MODEL,b,(24,16,12),audit=True)
                err+=roundoff[:,None];materr+=roundoff
                valid=(eig>=-8*materr)&(fractions[0]<=.01)&(w[:,0]>8*err[:,0])
                if sp=='gluon':valid&=fractions[1]<=.01
                record.append((w,err,eig,materr,*fractions,valid))
            names=('weighted','error','min_eigenvalue','matrix_error','signed_fraction','outside_fit_fraction','denom_valid')
            available=np.ones((len(b.flavors),32),dtype=bool)
            if tag=='PVGlue20':
                for j,l in enumerate(projector(sp)[0]):
                    available[0,j]=(l.K%2==1) if l.channel=='g' else (l.K%2==0)
            arrays=dict(zip(names,map(np.stack,zip(*record))))
            for key in ('weighted','error'):arrays[key][:,~available]=np.nan
            tmp=path.with_suffix('.partial.npz')
            np.savez_compressed(tmp,**arrays,available=available,k=ks,xbar=x,x_A=x/7,
                flavors=b.flavors,model=tag,Q_GeV=np.sqrt(.3) if sp=='quark' else 1.64,
                link='[+]' if sp=='quark' else '[+,+]')
            tmp.rename(path)
            print(path,flush=True)
if __name__=='__main__':build()
