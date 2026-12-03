"""Effective proton-core p wave constrained to removal energy and baseline orbital radius."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import spherical_jn
from scipy.interpolate import PchipInterpolator
from .convolution import ho

HC=.1973269804
def woods_saxon():
    dr=.035
    r=np.arange(dr,30.,dr)
    mu=.938*(6.533-.938+.009975)/(6.533+.009975)
    kinetic=HC**2/(2*mu)
    target=np.sqrt(2.5)*HC/.11
    def state(radius,depth):
        v=-depth/(1+np.exp((r-radius)/.65))+2*kinetic/r**2
        v+=.001439965*2*np.where(r>=radius,1/r,(3-(r/radius)**2)/(2*radius))
        eig,vec=eigh_tridiagonal(v+2*kinetic/dr**2,np.full(len(r)-1,-kinetic/dr**2),
                                  select='i',select_range=(0,0))
        u=vec[:,0]/np.sqrt(dr)
        return eig[0],u
    def fit(radius):
        depth=brentq(lambda d:state(radius,d)[0]+.009975,.005,.40)
        e,u=state(radius,depth)
        return np.sqrt(dr*np.sum((r*u)**2)),depth,e,u
    radius=brentq(lambda rad:fit(rad)[0]-target,1.1,4.8)
    rms,depth,e,u=fit(radius)
    p=np.linspace(0,2.5,1601)
    wave=np.sqrt(2/np.pi/HC**3)*dr*(spherical_jn(1,p[:,None]*r/HC)@(r*u))
    interp=PchipInterpolator(p,wave,extrapolate=False)
    norm=np.trapezoid(p*p*wave**2,p)
    p2=np.trapezoid(p**4*wave**2,p)
    def radial(momentum,width,p_shell):
        return interp(momentum)**2/(4*np.pi) if p_shell else ho(momentum,width,False)
    return radial,dict(R_fm=radius,diffuseness_fm=.65,depth_GeV=depth,energy_GeV=e,
                       radius_rms_fm=rms,p_rms_GeV=np.sqrt(p2),position_norm=dr*(u@u),momentum_norm=norm)
