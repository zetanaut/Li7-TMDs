"""Run from 8704c15 repo root: PYTHONPATH=src:. python /path/check_restricted_gluon.py.
Diagnostic only, not an approved production replacement for the full vertex.
Uses Eqs. (32),(42), Appendix A2/A3 of arXiv:2402.17556, and the delivered mass measure.
"""
import csv, sys
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from phase2.native import M, masses
from phase2.gluon_odd import odd

def restricted_eqs(x,t,order=96,loop_order=96,restricted=True):
    X,wt=masses(order,restricted)
    cutoff,kappa=(.384,1.28) if restricted else (.448,1.46)
    L=x*X**2+(1-x)*(cutoff**2-x*M*M)
    a,w=roots_legendre(loop_order); a=(a+1)/2; w=w/2
    C=L[:,None]+t*a*(1-a)
    # P^+ D1 = int_0^1 da a(1-a)/(4*pi*C^3); D2=-D1/2
    PD2=-(w*a*(1-a)/C**3).sum(axis=-1)/(8*np.pi)
    common=.57583*kappa**3*(1-x)**4*PD2*wt/((2*np.pi)**3*(t+L)**2)
    f=np.sum(common*(-48*M*(1-x)*(X-M*(1-x))))
    h_eq42=np.sum(common*(-96*M*(M-X*(1-x))))
    h_tab7=np.sum(common*(-96*M*(X-M*(1-x))))
    return np.array([f,h_eq42,h_tab7])

def main():
    writer=csv.writer(sys.stdout);writer.writerow(['x','t_GeV2','f_eq32','f_table','h_eq42','h_table7','h_imported','max_refinement_abs'])
    for x in [.001,.01,.1,.3,.6]:
        for t in [.02,.1,.5]:
            a=restricted_eqs(x,t); b=restricted_eqs(x,t,144,144)
            old=odd(x,t,96,96,restricted=True)
            assert np.allclose(a[[0,2]],old[:2],rtol=1e-11,atol=1e-11)
            assert np.all(old[2:]==0)
            writer.writerow([x,t,a[0],old[0],a[1],a[2],old[1],max(abs(a-b))])
if __name__=='__main__':main()
