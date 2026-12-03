"""Pointwise Hermitian spectrum for the literal finite-order source."""
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from phase2.production import MODEL
from phase2.convolution import Spectator
from recovery.checks import source
from recovery.model import Restricted
from .tables import write, BCR, TAB


def main():
    x=np.array([.1])
    rows=[]
    descriptions=[]
    for tag,z in [(BCR,.2+.3j),(TAB,np.sqrt(.1)*np.exp(.43j))]:
        isg=tag==TAB
        for link in [1,-1]:
            if isg:
                mats=source(Restricted()(x,np.array([z]),MODEL,link)[0],True)
                pairs=[('g',mats[0],mats[3])]
            else:
                mats=[source(Spectator('quark',alpha)(x,np.array([z]),MODEL,link)[0],False) for alpha in [0,.3]]
                pairs=list(zip(('u','d'),*mats))
            for fl,tree,full in pairs:
                odd=full-tree
                e,U=np.linalg.eigh(tree)
                scale=max(abs(e))
                null=U[:,abs(e)<1e-12*scale]
                proj=null.conj().T@odd@null
                projected=eigvalsh(proj) if null.shape[1] else []
                slope=min(projected,default=0.)
                threshold=''
                if null.shape[1]==0 and eigvalsh(full)[0]<0:
                    threshold=brentq(lambda s:eigvalsh(tree+s*odd)[0],0,1)
                vals=[]
                for lam in [0,.001,.01,.1,.3,1.]:
                    matrix=tree+lam*odd
                    herm=max(abs(matrix-matrix.conj().T).ravel())
                    assert herm<=1e-12*scale
                    ev=eigvalsh(matrix)
                    vals.append(ev[0])
                    rows.append(dict(model=tag,flavor=fl,link=link,xN=x[0],px=z.real,py=z.imag,t=abs(z)**2,
                                     strength=lam,hermiticity_residual=herm,nullity=null.shape[1],
                                     null_odd_eigenvalues=' '.join(f'{v:.12g}' for v in projected),
                                     **{f'eig_{i}':v for i,v in enumerate(ev)}))
                power=np.log(abs(vals[2]/vals[1]))/np.log(10) if vals[2]<0 and vals[1]<-1e-13*scale else ''
                kind=('finite threshold' if threshold!='' else 'linear' if slope < -1e-12*scale else
                      'quadratic' if power!='' and abs(power-2)<.03 else 'undetermined')
                descriptions.append(dict(model=tag,flavor=fl,link=link,tree_min=e[0],nullity=null.shape[1],
                                   null_odd_min=slope if len(projected) else '',power_001_to_01=power,
                                   threshold=threshold,full_min=vals[-1],classification=kind))
    write('positivity_scan.csv',rows)
    write('positivity_summary.csv',descriptions)


if __name__=='__main__':
    main()
