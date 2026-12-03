"""Independent Gaussian angular Bessel integration for f1 and g1L only."""
from dataclasses import replace
import numpy as np
from scipy.special import roots_laguerre, ive
from nuclear_model.impulse import A, MA, MN, longitudinal
from nuclear_model.inputs import SWAP
from nuclear_model.spin import spin_polynomial


def kernel(xbar,k,a,m,knots,order):
    z,y,w=longitudinal(xbar,a,m,order[0],knots)
    x=xbar/(A*y)
    t,wt=roots_laguerre(order[1])
    pt=a*np.sqrt(t)[None,:]
    pz=z[:,None]
    jac=1.
    if m.mode=='recoil':
        dz=pt**2/(2*MA*(1-y[:,None]))
        jac=1+dz/np.hypot(MA-MN+m.separation,pz)
        pz=pz+dz
    rel=(x[:,None] if m.transverse_recoil else 0)*pt
    eta=0. if k is None else 2*k*rel/m.beta
    factor=(w/y)[:,None]*wt*jac
    if k is not None:factor=factor*np.exp(-(k-rel)**2/m.beta)/(np.pi*m.beta)
    if m.mode!='frozen':
        factor*=np.exp(-(pz/a)**2)
    b0,b1,b2=[factor*ive(i,eta) for i in (0,1,2)]
    pp=np.zeros((len(x),3,3))
    pp[:,0,0]=(.5*pt*pt*(b0+b2)).sum(axis=1)
    pp[:,1,1]=(.5*pt*pt*(b0-b2)).sum(axis=1)
    pp[:,2,2]=(pz*pz*b0).sum(axis=1)
    pp[:,0,2]=pp[:,2,0]=(pt*pz*b1).sum(axis=1)
    pp*=2/(3*a*a)
    spin=np.einsum('zij,ijbc->zbc',pp,spin_polynomial())
    return x,b0.sum(axis=1),pp.trace(axis1=1,axis2=2),spin


def run(xbar,k,m,grid,order=(64,20)):
    """Exact PDF knots, positive radial and azimuthal angular measure."""
    if m.mode=='frozen' and xbar>=1:raise ValueError('outside frozen support')
    x,sw,pw,spin=kernel(xbar,k,m.ap,m,grid.x,order)
    f,g=grid(x)
    if m.ap!=m.ass:
        xs,sw,_,_=kernel(xbar,k,m.ass,m,grid.x,order)
        fs,gs=grid(xs)
    else:fs,gs=f,g
    swap=SWAP[:len(grid.flavors)]
    source=np.zeros((*f.shape[1:],16,4))
    source[:,:,:,0]=np.einsum('zmf,zc->mfc',f,spin[:,0],optimize=True)
    source[:,:,:,1]=np.einsum('zmf,zc->mfc',g,spin[:,3],optimize=True)
    def summation(weight,v):
        return np.einsum('z,zmf->mf',weight,v,optimize=True)
    source[:,:,0,0]+=2*(summation(pw,f)[:,swap]+summation(sw,fs+fs[:,:,swap]))
    def sumabs(v,vs):
        ps=summation(pw,v)
        return ps+2*(ps[:,swap]+summation(sw,vs+vs[:,:,swap]))
    denom=sumabs(abs(f),abs(fs))
    bad=sumabs(abs(f)*(f<abs(g)),abs(fs)*(fs<abs(gs)))
    return source,np.divide(bad,denom,out=np.zeros_like(bad),where=denom>0)
