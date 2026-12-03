"""Gaussian impulse integration with positive weights and the paper's F,G,H normalizations."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from .inputs import SWAP, TERMS, amplitudes
from .spin import projector, spin_polynomial

A=7
MN=.938
MA=6.533

@dataclass(frozen=True)
class Model:
    ap: float=.18
    ass: float=.16
    beta: float=.25
    lam: float=.5
    mode: str='recoil'
    separation: float=.010
    transverse_recoil: bool=True
    cutoff: float=.85
    def __post_init__(self):
        values=(self.ap,self.ass,self.beta,self.lam,self.cutoff,self.separation)
        if not all(np.isfinite(v) and v>0 for v in values) or self.separation>=MN:
            raise ValueError('invalid width, cutoff or separation')
        if self.mode not in ('frozen','smeared','recoil'):
            raise ValueError('unknown fraction prescription')

@lru_cache
def herm(n):
    return hermgauss(n)

@lru_cache
def leg(n):
    return leggauss(n)

def longitudinal(xbar,a,model,nz,knots=()):
    if model.mode=='frozen':
        h,w=herm(3)
        return a*h,np.full_like(h,1/A),w/np.sqrt(np.pi)
    residual=MA-MN+model.separation
    def z_at_y(y):
        if model.mode=='smeared':
            return MN*(A*y-1)
        d=MA*(1-y)
        return (residual**2-d**2)/(2*d)
    lo=max(-model.cutoff,z_at_y(xbar/A))
    hi=min(model.cutoff,MN*(A-1)) if model.mode=='smeared' else model.cutoff
    if lo>=hi:
        return (np.array([]),)*3
    # Panel boundaries at the PDF spline knots isolate endpoint curvature.
    boundaries=[lo,hi]
    for x in knots:
        if x>xbar/A:
            boundary=z_at_y(xbar/(A*x))
            if lo<boundary<hi:
                boundaries.append(boundary)
    edges=np.unique(boundaries)
    n=nz if len(edges)==2 else max(3,(nz+7)//8)
    node,weight=leg(n)
    half=np.diff(edges)[:,None]/2
    z=(edges[:-1,None]+half*(node+1)).ravel()
    w=(half*weight).ravel()
    y=(1+z/MN)/A if model.mode=='smeared' else (MA-np.hypot(residual,z)+z)/MA
    return z,y,w/(a*np.sqrt(np.pi))

def geometry(xbar,k,a,model,order,knots=(),azimuth=0.):
    """Gaussian averages of 1 and p_i p_j times q_+^d, for each y."""
    z,y,wz=longitudinal(xbar,a,model,order[0],knots)
    xn=xbar/(A*y)
    h,hw=herm(order[1])
    hx,hy=np.meshgrid(h,h,indexing='ij')
    wt=np.outer(hw,hw).ravel()/np.pi
    result=[]
    recoil=xn if model.transverse_recoil else np.zeros_like(xn)
    direction=np.exp(1j*azimuth)
    for damp in (False,True):
        # exp(-l^2/beta) exp(-l^2/lambda^2) has a new Gaussian width.
        b=1/(1/model.beta+int(damp)/model.lam**2)
        width=b+recoil*recoil*a*a
        shift=recoil*a*a*k/width
        sigma=a*np.sqrt(b/width)
        pt=(shift[:,None]+sigma[:,None]*(hx+1j*hy).ravel())*direction
        q=(k*direction-recoil[:,None]*pt)/model.lam
        pz=np.broadcast_to(z[:,None],pt.shape)
        jac=1.
        if model.mode=='recoil':
            d=MA*(1-y)
            delta=abs(pt)**2/(2*d[:,None])
            pz=pz+delta
            jac=1+delta/np.hypot(MA-MN+model.separation,z)[:,None]
        p=np.stack([pt.real,pt.imag,pz],axis=-1)
        longitudinal_weight=1 if model.mode=='frozen' else np.exp(-(pz/a)**2)*jac
        weights=(wz/y*b/model.beta*np.exp(-k*k/width)/(np.pi*width))[:,None]*wt*longitudinal_weight
        powers=range(1,4) if damp else (0,)
        for power in powers:
            moment=weights*q**power
            pp=np.einsum('zt,zti,ztj->zij',moment,p,p)*2/(3*a*a)
            # At fixed longitudinal node, four 16-component density responses.
            spin=np.einsum('zij,ijbc->zbc',pp,spin_polynomial())
            result.append((moment.sum(axis=1),np.trace(pp,axis1=1,axis2=2),spin))
    return xn,result

def kernels(moments,orbit,species):
    """Map each nucleon input to the linear nuclear F,G,ReH,ImH response."""
    glu=species=='gluon'
    nz=len(moments[0][0])
    ker=np.zeros((nz,len(TERMS),16,4))
    n=[]; z=[]; trans=[]; conjugate=[]
    for isotropic,radial,spin in moments:
        num,px,py,pz=spin.transpose(1,0,2)
        if orbit!='active':
            num=np.zeros_like(num)
            num[:,0]=isotropic if orbit=='s' else radial
            px=py=pz=np.zeros_like(px)
        n.append(num); z.append(pz); trans.append(px+1j*py); conjugate.append(px-1j*py)
    ker[:,0,:,0]=n[0].real
    ker[:,1,:,1]=z[0].real
    ker[:,2,:,1]=conjugate[1].real
    ker[:,7,:,0]=conjugate[1].imag
    if glu:
        flip={4:-.5j*z[2],5:-.25j*conjugate[3],6:.5*n[2],8:-.5j*trans[1]}
    else:
        flip={3:trans[0],4:z[1],5:.5*conjugate[2],6:-1j*n[1]}
    for term,h in flip.items():
        ker[:,term,:,2]=h.real
        ker[:,term,:,3]=h.imag
    return ker

def calculate(xbar,k,model,backend,scenario='plus',order=(48,8),azimuth=0.,
              by_input=False):
    if not (0<xbar<A and np.isfinite(k) and k>=0):
        raise ValueError('requires 0 < A*x_A < A and finite k >= 0')
    nf=len(backend.flavors)
    nm=len(getattr(backend,'members',(0,)))
    out=np.zeros((nm,nf,len(TERMS),16,4))
    if model.mode=='frozen' and xbar>=1:
        return out if by_input else out.sum(axis=2)
    for a,orbits in ((model.ap,('active','pair')),(model.ass,('s',))):
        xn,mom=geometry(xbar,k,a,model,order,getattr(backend,'x',()),azimuth)
        if not len(xn):
            continue
        proton=amplitudes(backend,xn,scenario)
        neutron=proton[:,:,SWAP[:nf]]
        for orbit in orbits:
            amp={'active':proton,'pair':2*neutron,'s':2*(proton+neutron)}[orbit]
            for species,inds in (('quark',[i for i in range(nf) if i!=6]),('gluon',[6])):
                ker=kernels(mom,orbit,species)
                out[:,inds]+=np.einsum('zmtb,zbcj->mtbcj',amp[:,:,inds],ker)
    return out if by_input else out.sum(axis=2)

def project(response):
    """Weighted coefficients including the STF factors; accepts member/flavor/16/4."""
    result=np.empty((*response.shape[:2],32))
    for f in range(response.shape[1]):
        inverse=projector('gluon' if f==6 else 'quark')[2]
        result[:,f]=response[:,f].reshape(-1,64)@inverse.T
    return result
