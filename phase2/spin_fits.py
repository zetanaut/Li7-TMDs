"""Official-grid transversity and comparison of JAM3D release means."""
import argparse,ast,csv,hashlib,json
from pathlib import Path
import lhapdf
import numpy as np
from .production import OUT,MODEL
from .convolution import direct,weighted,pauli
from nuclear_model.inputs import Q0

class Transversity:
    flavors=('u','d');swap=[1,0]
    def __init__(self,pdf,width):
        self.pdf=pdf;self.width=width
    def __call__(self,x,z,m,link):
        u,inv=np.unique(x,return_inverse=True)
        col=np.array([[self.pdf.xfxQ(i,float(xx),Q0)/xx for i in (2,1)] for xx in u])
        a=np.zeros((len(x),2,9))
        a[:,:,3]=col[inv]*(np.exp(-abs(z)**2/self.width)/(np.pi*self.width))[:,None]
        return pauli(a,z/.938,[])

def build(tables):
    lhapdf.setVerbosity(0);lhapdf.pathsPrepend(str(tables.resolve()))
    h='JAM22-transversity_proton_lo';s='JAM22-sivers_proton_lo'
    info=tables/h/(h+'.info');widths=ast.literal_eval(next(l.split(':',1)[1].strip() for l in info.read_text().splitlines() if l.startswith('widths_uv')))
    assert len(widths)==lhapdf.getPDFSet(h).size
    mat=[];hashes={};central=[]
    for j,w in enumerate(widths):
        p=lhapdf.mkPDF(h,j)
        fit=Transversity(p,w)
        mat.append(weighted(direct(.3,.45,MODEL,fit,(26,16,16)),fit.flavors))
        if j==0:central=weighted(direct(.3,.45,MODEL,fit,(46,36,24)),fit.flavors)
    for name in [h,s]:
        for file in (tables/name).glob('*'):
            if file.is_file():hashes[str(file.relative_to(tables))]=hashlib.sha256(file.read_bytes()).hexdigest()
    (OUT/'spin_fits_sha256.json').write_text(json.dumps(hashes,indent=1))
    np.savez_compressed(OUT/'transversity_grid.npz',weighted=mat,member0_refined=central,flavors=['u','d'],Q_GeV=Q0,
                        link='[+]',xbar=.3,k=.45,width_GeV2=widths)
    jar=np.load(OUT/'jam3d_components.npz')['nucleon_at_xN_03_k045']
    with (OUT/'spin_fit_crosscheck.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(['fit','flavor','x_N','Q_GeV','release_central_collinear','jar_ensemble_mean'])
        for j,name in enumerate([h,s]):
            pdf=lhapdf.mkPDF(name,0)
            for i,ident in enumerate([2,1]):
                writer.writerow([name,['u','d'][i],.3,Q0,pdf.xfxQ(ident,.3,Q0)/.3,jar[:,4*j+2*i].mean()])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tables',type=Path);build(p.parse_args().tables)
