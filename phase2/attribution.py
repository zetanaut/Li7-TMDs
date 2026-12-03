"""Independent constituent attribution and integrated spin-prescription diagnostic."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from nuclear_model.spin import projector,spin_polynomial
from nuclear_model.inputs import JamGrid,TERMS
from nuclear_model.moments import collinear
from nuclear_model.impulse import A,MA,MN
from .convolution import Spectator,direct,weighted,rotate,ho
from .production import OUT,MODEL
from .radial import woods_saxon

def build(repo):
    with (OUT/'component_responses.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(['model','Q_GeV','link','spin','xbar','k','flavor','label','total',*TERMS])
        for sp,alpha,q in [('quark',.3,np.sqrt(.3)),('gluon',0.,1.64)]:
            b=Spectator(sp,alpha)
            for rotated in (False,True):
                rows=[]
                for term in range(9):
                    bi=Spectator(sp,alpha,component=term)
                    rows.append(weighted(direct(.3,.45,MODEL,bi,rotation=rotated),b.flavors))
                total=weighted(direct(.3,.45,MODEL,b,rotation=rotated),b.flavors)
                assert np.max(abs(sum(rows)-total))<1e-9
                for i,fl in enumerate(b.flavors):
                    for j,l in enumerate(projector(sp)[0]):
                        w.writerow([sp,q,'[+,+]' if fl=='g' else '[+]','rotated' if rotated else 'canonical',
                                    .3,.45,fl,l.id(),total[i,j],*np.array(rows)[:,i,j]])
    grid=JamGrid(repo);nc=collinear(grid)
    radial,_=woods_saxon()
    z0,w0=roots_legendre(80);u,wu=roots_legendre(64)
    phi=np.arange(16)*2*np.pi/16
    v=np.stack(np.broadcast_arrays(np.sqrt(1-u*u)[:,None]*np.cos(phi),np.sqrt(1-u*u)[:,None]*np.sin(phi),u[:,None]),axis=-1).reshape(-1,3)
    spin=np.einsum('ni,nj,ijbc->nbc',v,v,spin_polynomial(),optimize=True)
    response=projector('quark')[2][18].reshape(16,4)[:,1]
    records=[]
    for name,rad in [('HO',ho),('WS',radial)]:
        for rot in (False,True):
            spec=np.zeros(2)
            for r,dr in zip((1+z0)*.9,w0*.9):
                p=r*v;sz=(rotate(spin,p) if rot else spin)[:,3]@response
                mr=MA-MN+MODEL.separation;y=(MA-np.hypot(mr,r)+p[:,2])/MA
                d=MA*(1-y);ok=(abs((mr*mr-d*d)/(2*d))<MODEL.cutoff)&(y>0)&(y<1)
                weight=dr*r*r*rad(r,.11,True)*np.repeat(wu,16)*(2*np.pi/16)*ok
                spec+=np.array([weight@sz,weight@(sz*y)])
            vals=[]
            for nf,(i,j) in enumerate([(0,2),(1,3),(4,5)]):
                vals.append([grid.flavors[i],spec[0]*(nc[0,i,1]+nc[0,j,1]),spec[1]*(nc[1,i,1]-nc[1,j,1])])
            records.append(dict(radial=name,rotation=rot,spectral_N1_N2=spec.tolist(),g30_axial_N1_N2=vals))
    (OUT/'rotated_moments.json').write_text(json.dumps(records,indent=1))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repo',type=Path);build(p.parse_args().repo)
