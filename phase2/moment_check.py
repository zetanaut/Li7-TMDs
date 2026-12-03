"""Independent finite-window integration over the reported TMD variables."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from nuclear_model.inputs import JamGrid
from nuclear_model.impulse import A,project
from .minimal import run
from .production import MODEL,OUT

def calculate(grid,subnodes,nk):
    lower=max(3*grid.x[0],1e-5)
    edges=np.unique(np.r_[np.geomspace(lower,.05,14),np.linspace(.05,1,21),[1.1,1.25,1.45,1.65,1.94]])
    t,tw=roots_legendre(subnodes);k,kw=roots_legendre(nk);k=(k+1)*1.6;kw*=1.6
    out=np.zeros(9)
    for lo,hi in zip(edges,edges[1:]):
        for x,wx in zip(lo+(hi-lo)*(1+t)/2,tw*(hi-lo)/(2*A)):
            vals=np.zeros(9)
            for kp,wk in zip(k,kw):
                r,_=run(x,kp,MODEL,grid,(32,12))
                w=project(r)[0]
                number=w[:,0];tensor=w[:,8];axial=w[:,18]
                mult=2*np.pi*kp*wk
                vals+=mult*np.array([number[0]-number[2],number[1]-number[3],
                    x/A*sum(number),x/A*sum(number) if x>1 else 0,
                    x/A*sum(tensor),tensor[0]-tensor[2],axial[0]+axial[2],
                    x/A*(axial[0]-axial[2]),x/A*(axial[1]-axial[3])])
            out+=wx*vals
    return dict(zip(['uv','dv','momentum','above_one_momentum','tensor_momentum','u_tensor_valence_N1',
                     'u_axial_plus_N1','u_axial_minus_N2','d_axial_minus_N2'],out))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repo',type=Path);g=JamGrid(p.parse_args().repo)
    (OUT/'finite_window_moments.json').write_text(json.dumps({str((a,b)):calculate(g,a,b)
                            for a,b in [(4,12),(6,18)]},indent=1))
