"""Matched-scale independent fits, using the official LHAPDF interpolator."""
import argparse,csv
import hashlib,json
from pathlib import Path
import lhapdf
import numpy as np
from nuclear_model.inputs import IDS,FLAVORS,Q0,SWAP
from nuclear_model.spin import projector
from .minimal import kernel
from .production import MODEL,OUT

def compute(bdssv,nnpdf):
    lhapdf.setVerbosity(0)
    lhapdf.pathsPrepend(str(bdssv.parent));lhapdf.pathsPrepend(str(nnpdf.parent))
    # Split fractions at both grids' x knots; kernel independent of PDF replica.
    sets=[nnpdf,bdssv]
    def knots(folder):
        return np.fromstring(next(iter((folder/(folder.name+'_0000.dat')).read_text().split('---')[1].strip().splitlines())),sep=' ')
    knots_=np.unique(np.concatenate([knots(s) for s in sets]))
    x,sw,pw,spin=kernel(.3,.45,.11,MODEL,knots_,(48,24))
    weights=spin[:,3]@projector('quark')[2][18].reshape(16,4)[:,1]
    def evaluate(pdf,points):
        return np.array([[vals.get(i,0.)/v for i in IDS] for v in points for vals in [pdf.xfxQ(float(v),Q0)]])
    data=[]; hashes={};curves=[]
    for folder in sets:
        files=sorted(folder.glob('*.dat'))
        vals=[]
        for index,file in enumerate(files):
            pdf=lhapdf.mkPDF(folder.name,index)
            if not all(pdf.inRangeX(float(v)) for v in [x.min(),x.max()]):raise ValueError('outside support')
            f=evaluate(pdf,x)
            if folder==nnpdf:
                result=pw@f+2*(pw@f[:,SWAP])+2*(sw@(f+f[:,SWAP]))
            else:
                result=weights@f
                h=.0025;xx=.3+h*np.arange(-2,3)
                g=evaluate(pdf,xx)
                gp=(g[3]-g[1])/(2*h)
                gpp=(g[3]-2*g[2]+g[1])/h**2
                curves.append(2*g[2]+4*.3*gp+.3**2*gpp)
            vals.append(result)
            hashes[str(Path(folder.name)/file.name)]=hashlib.sha256(file.read_bytes()).hexdigest()
        data.append(np.stack(vals))
        meta=folder/(folder.name+'.info')
        hashes[str(Path(folder.name)/meta.name)]=hashlib.sha256(meta.read_bytes()).hexdigest()
    np.savez_compressed(OUT/'independent_fits.npz',f00=data[0],g30=data[1],curvature=curves,Q_GeV=Q0,
                        flavors=FLAVORS,xbar=.3,k=.45,link='[+] or [+,+]',pdf='NNPDF40_nlo_as_01180',ppdf='BDSSV24-NLO')
    (OUT/'independent_input_sha256.json').write_text(json.dumps(hashes,indent=1))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('bdssv',type=Path);p.add_argument('nnpdf',type=Path)
    compute(**vars(p.parse_args()))
