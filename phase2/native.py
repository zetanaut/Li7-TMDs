"""Published radial TMDs. Arguments x and t denote x_N and |l_T|^2 in GeV^2."""
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

M=.938
DIQUARKS=((.822,.609,.847),(1.492,.716,1.061),(.890,.376,.880))
NAMES=('f1','g1L','g1T','h1','h1Lperp','h1Tperp','h1perp','f1Tperp')

@lru_cache
def coupling(index):
    mass,cut,c=DIQUARKS[index]
    def integrated(x):
        s=1-x
        L=x*mass**2+s*cut**2-x*s*M*M
        A=(.3+x*M)**2
        num=(2*A+L)*s**3 if index==0 else (2*A*s*s+(1+x*x)*L)*s
        return num/(24*(2*np.pi)**2*L**3)
    return c*c/quad(integrated,0,1,epsabs=1e-13)[0]

def bcr(x,t,alpha=1.):
    """Eight BCR dipole TMDs. Last two columns are linear in the explicit alpha_s."""
    s=1-x; B=.3+x*M
    contributions=[]
    for i,(mass,cut,c) in enumerate(DIQUARKS):
        L=x*mass**2+s*cut**2-x*s*M*M
        common=coupling(i)*s/(2*(2*np.pi)**3*(t+L)**4)
        odd=coupling(i)*M*(4*np.pi*4/3*alpha)*s*s*B/(4*(2*np.pi)**4*L*(t+L)**3)
        if i==0:
            h=common*s*s*B**2
            gT=2*M*B*s*s*common
            cols=(common*s*s*(B**2+t),common*s*s*(B**2-t),gT,h,-gT,
                  -2*M*M*s*s*common,-s*odd,-s*odd)
        else:
            spin=t*(1+x*x); other=B**2*s*s
            hL=common*2*M*B*s
            cols=(common*(spin+other),common*(spin-other),x*hL,
                  -2*t*x*common,hL,t*0,-odd,x*odd)
        contributions.append(np.stack(np.broadcast_arrays(*cols),axis=-1))
    return np.stack([contributions[0]+contributions[1],contributions[2]],axis=-2)

@lru_cache
def masses(order,restricted=False):
    v,w=roots_legendre(order);u=(v+1)/2
    mass=M+u*u/(1-u)
    dmass=w*.5*u*(2-u)/(1-u)**2
    mu2=mass**2-M**2
    A,a,b,C,D,sigma=(4.29,.73,1.33,350,.586,.41) if restricted else (6.,.78,1.38,346,.548,.5)
    rho=mu2**a*(A/(2.1+mu2**b)+C/(np.pi*sigma)*np.exp(-((mass-D)/sigma)**2))
    return mass,dmass*rho

def gluon_even(x,t,order=48):
    """PVGlue20 replica 11. Equations (14)-(17) with dipole propagators cancelled."""
    x,t=np.broadcast_arrays(x,t);x=x[...,None];t=t[...,None]
    X,w=masses(order);s=1-x;L=x*X**2-x*s*M**2
    a,b=1.46,.414;v=2*M*a-(X+M)*b;d=X-M*s
    factor=w*s*s/((2*np.pi)**3*(t+L+s*.448**2)**4)
    f=((x*v)**2*(d*d+t)+2*t*(t+x*X**2)*b*b+2*t*M*M*s*(4*a*a-x*b*b))/(4*x*M*M)
    g=v*(t*(2-x)*(2*M*a-(X-M)*b)+2*M*x*d*d*a-
         ((X+M)*x*(L+s*(X-M)**2)+2*M*x*t)*b)/(4*M*M)
    gt=-v*(d*(2*M*s*a+x*X*b)+t*b)/(2*M)
    hu=(4*M*M*s*a*a+(L+t)*b*b)/x
    return np.stack([(factor*y).sum(axis=-1) for y in (f,g,gt,hu)],axis=-1)
