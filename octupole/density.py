"""Tree density floor probes and source spectral screening on all six slices."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import numpy as np
from central_pauli import CentralPauli, M, K1, CUT
from run_extension import Quarks
from octupole.expansion import cases
from octupole.integrate import shells, WIDTHS
from octupole.dense_grid import XS,POINTS
from phase2.convolution import ho
from phase2.native import masses,bcr
from recovery.checks import source
from phase2.production import MODEL

OUT=Path("octupole")
def floor(x):
    probes=np.array([0.,.04,.08,.12,.16,.20,.25,.32,.45,.60,.65,1.])
    den=np.zeros((3,len(probes),3))
    mass,wm=masses(48,True)
    for r,xn,z,w,_ in shells(x,0.,(36,24,24),1.3,MODEL):
        # Only f00 enters the floor test. For an unpolarized target the active
        # p-shell spin trace is one in every direction.
        for j,k in enumerate(probes):
            t=abs(k+z)**2
            xx=xn[:,None]
            s=1-xx
            d=mass-M*s
            L=xx*mass**2+s*(CUT**2-xx*M*M)
            tg=t[:,None]
            gf=(K1**2*s*s/((2*np.pi)**3*(tg+L)**4)*(xx*(d*d+tg)+2*tg*s/xx))@wm
            scalar=np.column_stack((bcr(xn,t,0)[:,:,0],gf))
            proton=w@scalar
            neutron=proton[[1,0,2]]
            for i,width in enumerate(WIDTHS):
                den[i,j]+=ho(r,width,True)*(proton+2*neutron)+2*ho(r,width,False)*(proton+neutron)
    return [(x,k,width,fl,den[i,j,l]) for i,width in enumerate(WIDTHS) for j,k in enumerate(probes) for l,fl in enumerate(("u","d","g"))]

def screen(job):
    x,k=job
    rows=[]
    for sp,b in (("gluon",CentralPauli()),("quark",Quarks())):
        keys=[]
        for fl,cp in ([("g",cp) for cp in (-.414,-.207,0,.207,.414)] if sp=="gluon" else [("u",None),("d",None)]):
            keys.extend([(fl,cp,l) for l in (0,1,-1)])
        numerator=np.zeros((len(keys),3))
        denominator=np.zeros_like(numerator)
        for r,xn,z,w,_ in shells(x,k,(26,18,16),1.3,MODEL):
            # Reflect phi around the k axis. Azimuthal covariance gives equal
            # source spectra at conjugate intrinsic transverse momenta.
            subset=np.arange(len(z)).reshape(-1,16)[:,:9].ravel()
            weight=w[subset]*np.tile([1,2,2,2,2,2,2,2,1],len(z)//16)
            mat=source(b(xn[subset],abs(z[subset]).astype(complex),MODEL,1),sp=="gluon")
            for fl,cp,tree,odd in cases(mat,sp):
                dt=np.trace(tree,axis1=-2,axis2=-1).real/2
                for l in (0,1,-1):
                    eig=np.linalg.eigvalsh(tree+l*odd)
                    bad=eig[:,0]<-1e-12*np.max(abs(eig),axis=1)
                    d=weight@dt
                    n=weight@(dt*bad)
                    target=keys.index((fl,cp,l))
                    swap=fl if sp=="gluon" else ("d" if fl=="u" else "u")
                    partner=keys.index((swap,cp,l))
                    for j,width in enumerate(WIDTHS):
                        wp,ws=ho(r,width,True),ho(r,width,False)
                        numerator[target,j]+=(wp+2*ws)*n
                        numerator[partner,j]+=(2*wp+2*ws)*n
                        denominator[target,j]+=(wp+2*ws)*d
                        denominator[partner,j]+=(2*wp+2*ws)*d
        for i,(fl,cp,l) in enumerate(keys):
            for j,width in enumerate(WIDTHS):
                rows.append((x,k,width,fl,cp,l,numerator[i,j]/denominator[i,j]))
    return rows

def main():
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name,func,jobs,header in [
            ("floor",floor,XS,"xbar k_GeV width flavor f00"),
            ("source_screen",screen,POINTS,"xbar k_GeV width flavor cP direction negative_density_fraction")]:
            with (OUT/(name+".csv")).open("w") as f:
                writer=csv.writer(f)
                writer.writerow(header.split())
                for i,rows in enumerate(pool.map(func,jobs),1):
                    writer.writerows(rows)
                    if i%100==0 or i==len(jobs):
                        print(name,i,"/",len(jobs),flush=True)
if __name__=="__main__":
    main()
