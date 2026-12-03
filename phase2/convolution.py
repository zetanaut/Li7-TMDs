"""Direct lab-frame integration of the one-body spin response."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from nuclear_model.impulse import A, MA, MN
from nuclear_model.inputs import AnalyticFixture, amplitudes
from nuclear_model.spin import spin_polynomial, projector, SIGMA
from .native import bcr, gluon_even, M


def pauli(tmd, q, gluons):
    """Columns n,Px,Py,Pz of each Hermitian projection, q=(lx+i ly)/mass."""
    f,g,gt,ht,hl,h2,hu,fs,low = np.moveaxis(tmd,-1,0)
    q = q[:,None]
    out = np.zeros((*f.shape,4,4))
    out[:,:,0,0] = f
    out[:,:,0,1] = fs*q.imag
    out[:,:,0,2] = -fs*q.real
    out[:,:,1,1] = gt*q.real
    out[:,:,1,2] = gt*q.imag
    out[:,:,1,3] = g
    h = np.stack((-1j*hu*q, ht+.5*h2*q*q, 1j*(ht-.5*h2*q*q), hl*q),axis=-1)
    for i in gluons:
        z=q[:,0]
        h[:,i,0]=.5*hu[:,i]*z*z
        h[:,i,1]=-.5j*low[:,i]*z-.25j*h2[:,i]*z**3
        h[:,i,2]=.5*low[:,i]*z-.25*h2[:,i]*z**3
        h[:,i,3]=-.5j*hl[:,i]*z*z
    out[:,:,2,:]=h.real
    out[:,:,3,:]=h.imag
    return out


class Fixture:
    flavors=('u','d','ubar','dbar','s','sbar','g')
    swap=[1,0,3,2,4,5,6]
    def __call__(self,x,z,model,link):
        t=abs(z)**2
        a=amplitudes(AnalyticFixture(),x,'plus' if link==1 else 'minus')[:,0]
        a[:,:,[2,4,5,6,7,8]]*=np.exp(-t/model.lam**2)[:,None,None]
        a*= (np.exp(-t/model.beta)/(np.pi*model.beta))[:,None,None]
        return pauli(a,z/model.lam,[6])


class Spectator:
    def __init__(self,species,alpha=0.,mass_order=48,component=None):
        self.component=component
        self.species=species
        self.alpha=alpha
        self.mass_order=mass_order
        self.flavors=('u','d') if species=='quark' else ('g',)
        self.swap=[1,0] if species=='quark' else [0]
    def __call__(self,x,z,model,link):
        t=abs(z)**2
        a=np.zeros((len(x),len(self.flavors),9))
        if self.species=='quark':
            b=bcr(x,t,self.alpha)
            a[:,:,:7]=b[:,:,:7]
            a[:,:,6]*=link
            a[:,:,7]=link*b[:,:,7]
            if self.component is not None:a*=np.eye(9)[self.component]
            return pauli(a,z/M,[])
        f,g,gt,hu=gluon_even(x,t,self.mass_order).T
        a[:,0,0]=f
        a[:,0,1]=g
        a[:,0,2]=-gt
        a[:,0,6]=hu
        if self.component is not None:a*=np.eye(9)[self.component]
        return pauli(a,z/M,[0])


def ho(r,a,p_shell):
    radial=np.exp(-(r/a)**2)/(np.pi**1.5*a**3)
    return radial*2*r*r/(3*a*a) if p_shell else radial


def rotate(spin,p):
    """Active canonical-to-rotated prescription U=(a-i sigma.b)/sqrt(a²+b²)."""
    x,y,z=p.T
    b=np.stack((-y,x,np.zeros_like(x)),axis=-1)
    a=MN+np.sqrt(MN**2+(p*p).sum(axis=1))+z
    b2=(b*b).sum(axis=1)
    v=spin[:,1:].transpose(0,2,1)
    dot=np.einsum('nci,ni->nc',v,b)
    rot=((a*a-b2)[:,None,None]*v+2*dot[:,:,None]*b[:,None,:]+
         2*a[:,None,None]*np.cross(b[:,None,:],v))/(a*a+b2)[:,None,None]
    return np.concatenate((spin[:,:1],rot.transpose(0,2,1)),axis=1)


def direct(xbar,k,model,backend,order=(32,20,20),rmax=1.3,angle=0.,link=1,
           rotation=False,radial=ho,audit=False):
    if not (0<xbar<A and k>=0 and link in (-1,1)):
        raise ValueError('invalid kinematic point or staple')
    nr,nu,nphi=order
    rs,rw=roots_legendre(nr)
    us,uw=roots_legendre(nu)
    phi=np.arange(nphi)*2*np.pi/nphi
    residual=MA-MN+model.separation
    def yedge(z):
        return ((1+z/MN)/A if model.mode=='smeared'
                else (MA-np.hypot(residual,z)+z)/MA)
    out=np.zeros((len(backend.flavors),16,4))
    fractions=np.zeros((3,len(backend.flavors)))
    for r,dr in zip((1+rs)*rmax/2,rw*rmax/2):
        if model.mode=='frozen':
            if xbar>=1: continue
            lo,hi=-1.,1.
            mid,slope=1/A,0.
        else:
            mid,slope=((1/A,r/(A*MN)) if model.mode=='smeared' else
                       ((MA-np.hypot(residual,r))/MA,r/MA))
            lo=max(-1.,(max(xbar/A,yedge(-model.cutoff))-mid)/slope)
            hi=min(1.,(min(1.,yedge(model.cutoff))-mid)/slope)
            if lo>=hi:continue
        u=(hi+lo)/2+(hi-lo)/2*us
        radius=np.sqrt(1-u*u)[:,None]
        v=np.stack(np.broadcast_arrays(radius*np.cos(phi),radius*np.sin(phi),u[:,None]),axis=-1).reshape(-1,3)
        y=np.repeat(mid+slope*u,nphi)
        xn=xbar/(A*y)
        p=r*v
        z=k*np.exp(1j*angle)-(xn if model.transverse_recoil else 0)*(p[:,0]+1j*p[:,1])
        ops=backend(xn,z,model,link)
        spin=np.einsum('ni,nj,ijbc->nbc',v,v,spin_polynomial(),optimize=True)
        if rotation:spin=rotate(spin,p)
        weight=dr*r*r*(hi-lo)/2*(2*np.pi/nphi)*np.repeat(uw,nphi)/y
        wp=weight*radial(r,model.ap,True)
        ws=weight*radial(r,model.ass,False)
        out+=np.einsum('n,nfjb,nbc->fcj',wp,ops,spin,optimize=True)
        scalar=ops[:,:,:,0]
        neutron=scalar[:,backend.swap]
        out[:,0,:]+=2*(np.einsum('n,nfj->fj',wp,neutron)+
                        np.einsum('n,nfj->fj',ws,scalar+neutron))
        if audit:
            n=scalar[:,:,0]
            bad=np.zeros_like(n,dtype=bool)
            for i,fl in enumerate(backend.flavors):
                basis=SIGMA[[0,2,3,1] if fl=='g' else [0,3,1,2]].copy()
                basis[1 if fl=='g' else 3]*=-1
                matrix=np.einsum('nab,auv,bij->nuivj',ops[:,i],basis,SIGMA).reshape(-1,4,4)/2
                eig=np.linalg.eigvalsh(matrix)
                bad[:,i]=eig[:,0]<-1e-12*np.max(abs(eig),axis=1)
            domain=(xn<.001)|(xn>.7)
            for j,arr in enumerate((abs(n),abs(n)*bad,abs(n)*domain[:,None])):
                fractions[j]+=wp@arr+2*wp@arr[:,backend.swap]+2*ws@(arr+arr[:,backend.swap])
    if audit:return out,fractions[1:]/fractions[:1]
    return out


def weighted(response,flavors):
    return np.stack([projector('gluon' if fl=='g' else 'quark')[2]@v.ravel()
                     for fl,v in zip(flavors,response)])
