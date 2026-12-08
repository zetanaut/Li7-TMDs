"""Independent central Pauli rescattering extension (not PVGlue24 full-vertex fit).

Run within the existing Li7-TMDs checkout with src
on PYTHONPATH. The emission vertices are the restricted fit (kappa1=1.28 GeV^2,
kappa2=0). The rescattering vertex has an independent Pauli coupling cP in GeV^2.
All returned responses are signed tree + single-exchange interference estimates.
"""
import numpy as np
from functools import lru_cache
from scipy.special import roots_legendre
from phase2.native import M, masses
from recovery.model import pd2
from phase2.convolution import pauli

K1, CUT, GS = 1.28, .384, .57583

@lru_cache(None)
def nodes(n):
    a,w=roots_legendre(n);a=(1+a)/2
    return a*(1-a), w*a*(1-a)/(16*np.pi)

def masters(L,t,order=24):
    """P+ times the loop integrals D1, J-D1/2, and <ly^2>.
    L is the positive squared mass scale, t is transverse momentum squared.
    J = <(lx/p)^2> minus the isotropic variance/t. Use symmetry to
    evaluate J-D1/2 without cancellation at t=0.
    """
    a,w=nodes(order); C=L[...,None]+t[...,None]*a
    I=2*w/C**3
    return I.sum(axis=-1), -(I*a).sum(axis=-1), (.5*w/C**2).sum(axis=-1)

def fixed_mass(x,t,X,loop_order=24):
    """Return unweighted restricted even and weighted odd spin operators.
    Odd columns: F_y, Im H_x, Re H_y, Im H_z at momentum (sqrt(t),0).
    Spin coefficients refer to Cartesian Pauli matrices, not half-spin.
    The last two returns are Dirac interference and the central Pauli contribution
    for cP = 1 GeV^2.
    No spectator spectral weight is included here.
    """
    s=1-x;d=X-M*s;p=np.sqrt(t)
    L=x*X**2+s*(CUT**2-x*M*M)
    even=K1**2*s*s/((2*np.pi)**3*(t+L)**4)
    f=even*(x*(d*d+t)+2*t*s/x)
    g=even*(t*(2-x)+x*d*d)
    gt=even*2*M*d*s
    hu=even*4*M*M*s/x
    common=-12*x*GS*s**4/((2*np.pi)**3*(t+L)**2)
    # D1=-2D2 by reflection l -> -p-l; D2 evaluated stably.
    D=-2*pd2(L,t)
    lx=-p*D/2
    dirac=common[...,None]*K1**3*np.stack(np.broadcast_arrays(
       4*lx*d*(x-1)/x,4*lx*d/x,-4*lx*d/x,0*D),axis=-1)
    D,Q,V=masters(L,t,loop_order)
    # Independent symbolic cut trace, integrated over l_x,l_y.
    hx=2*p/(M*x*x)*(-.5*x*x*d*d*D+x*(2-x)*t*Q+2*V)
    y00=-2*p/(M*x*x)*(-.5*x*x*d*d*D+(2-x)**2*t*Q+2*(2-x)*V)
    y11=2*p/(M*x)*(-.5*x*d*d*D+x*t*Q+2*V)
    hz=2*s*d*t/(M*x)*(Q-D/2)
    # Trace projections: F=(a_xx+a_yy)/2, H=(a_xx-a_yy)/2+i a_xy.
    odd=common[...,None]*K1**2*np.stack(((y00+y11)/2,hx,(y00-y11)/2,hz),axis=-1)
    return np.stack((f,g,gt,hu),axis=-1),dirac,odd

class CentralPauli:
    """Simultaneously convolve restricted tree and signed interference components.
    flavors are four copies of g: tree, Dirac only, unit-Pauli only (odd
    part alone, zero unpolarized denominator), and full signed scenario.
    Linear superposition in cP is exact at the retained order.
    """
    flavors=('g',)*4;swap=list(range(4))
    def __init__(self,cP=.414,mass_order=48,loop_order=24):
        self.cP=cP;self.mass_order=mass_order;self.loop_order=loop_order
    def __call__(self,x,z,model,link):
        X,w=masses(self.mass_order,True)
        x=x[:,None];t=abs(z[:,None])**2
        ev,di,pa=fixed_mass(x,t,X,self.loop_order)
        ev,di,pa=(np.einsum('nmc,m->nc',v,w) for v in (ev,di,pa))
        a=np.zeros((len(x),4,9))
        for j,v in zip((0,1,2,6),ev.T):a[:,[0,1,3],j]=v[:,None]
        # Use the already validated even projection; add the raw odd
        # spin tensor, rotated from k along x. Avoid inverse powers of k.
        out=pauli(a,z/M,range(4))
        phi=np.angle(z);c=np.cos(phi);s=np.sin(phi);phase=np.exp(2j*phi)
        for i,v in [(1,di),(2,pa),(3,di+self.cP*pa)]:
            fy,hx,hy,hz=v.T*link
            out[:,i,0,1]=-s*fy;out[:,i,0,2]=c*fy
            H=np.stack((phase*(1j*c*hx-s*hy),phase*(1j*s*hx+c*hy),phase*1j*hz),axis=-1)
            out[:,i,2,1:]=H.real;out[:,i,3,1:]=H.imag
        return out
