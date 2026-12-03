"""Support, source and nuclear checks on the matched independent central sets."""
import argparse,csv
from pathlib import Path
import lhapdf
import numpy as np
from nuclear_model.inputs import IDS,FLAVORS,Q0
from nuclear_model.impulse import project
from .minimal import run
from .production import OUT,MODEL,mineig

def audit(bdssv,nnpdf):
    lhapdf.setVerbosity(0)
    folders=(nnpdf,bdssv)
    for s in folders:lhapdf.pathsPrepend(str(s.parent))
    class Pair:
        flavors=FLAVORS
        def __init__(self):
            self.pdf=[lhapdf.mkPDF(s.name,0) for s in folders]
            self.x=np.unique(np.concatenate([np.fromstring((s/(s.name+'_0000.dat')).read_text().split('---')[1].strip().splitlines()[0],sep=' ') for s in folders]))
        def __call__(self,x):
            return tuple(np.array([[v.get(i,0.)/t for i in IDS] for t in x for v in [p.xfxQ(float(t),Q0)]])[:,None,:] for p in self.pdf)
    g=Pair()
    s,bad=run(.3,.45,MODEL,g,(72,28))
    w=project(s)[0];coarse=project(run(.3,.45,MODEL,g,(36,16))[0])[0]
    err=abs(w-coarse)+96*np.finfo(float).eps*w[:,:1]
    eig=mineig(s,g.flavors)[0]
    z=np.load(OUT/'independent_fits.npz')
    with (OUT/'alternative_summary.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(['flavor','f00','g30','observed_error','negative_fraction','min_eigenvalue',
                                               'central_ratio','indep_q16','indep_q84','fixed_q16','fixed_q84'])
        for j,fl in enumerate(g.flavors):
            ok=(w[j,0]>8*err[j,0]) and eig[j]>=-8*err[j,0] and bad[0,j]<=.01
            den=z['f00'][1:,j];num=z['g30'][1:,j]
            if ok and np.all(den>0):
                lo,hi=np.quantile((num[:,None]/den[None,:]).ravel(),[.16,.84])
                fixed=np.quantile(num/w[j,0],[.16,.84])
            else:lo=hi='';fixed=['','']
            writer.writerow([fl,w[j,0],w[j,18],err[j,18],bad[0,j],eig[j],w[j,18]/w[j,0] if ok else '',lo,hi,*fixed])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('bdssv',type=Path);p.add_argument('nnpdf',type=Path)
    audit(**vars(p.parse_args()))
