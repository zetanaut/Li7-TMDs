"""Integrate the actual x_A-dependent canonical BCR collinear g30 and h31[0]."""
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from nuclear_model.impulse import MA,MN
from nuclear_model.spin import SIGMA, density, projector, spin_polynomial
from nuclear_model.checks import npol, tensors
from phase2.convolution import ho
from phase2.production import MODEL
from phase2.native import bcr
from .tables import OUT, write


def gauss(n,lo,hi):
    t,w=roots_legendre(n)
    return lo+(hi-lo)*(1+t)/2,w*(hi-lo)/2


def identities():
    rng=np.random.default_rng(171)
    worst=0.
    for _ in range(12):
        v=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        rho=v@v.conj().T
        rho/=rho.trace()
        p=rng.normal(size=3)*MODEL.ap
        n,pol=npol(p,rho)
        expected=np.r_[n,pol]*2/(3*MODEL.ap**2)*np.exp(-p@p/MODEL.ap**2)/(np.pi**1.5*MODEL.ap**3)
        worst=max(worst,max(abs(np.einsum('aij,ji->a',SIGMA,density(p,rho,MODEL.ap))-expected)))
    # CG probabilities for mL=(1,0,-1), descending spin projection within each pair.
    V=np.zeros((6,4))
    V[0,0]=V[5,3]=1
    V[1,1]=V[4,2]=np.sqrt(1/3)
    V[2,1]=V[3,2]=np.sqrt(2/3)
    sz=np.tile([.5,-.5],3)
    j,_,o=tensors()
    op=V.T@np.diag(np.repeat([1,-2,1],2)*sz)@V
    e1=np.max(abs(V.T@np.diag(sz)@V-j[2]/3))
    e2=np.max(abs(op-o.reshape(3,3,3,4,4)[2,2,2]-2*j[2]/15))
    assert worst<1e-11 and max(e1,e2)<1e-14
    return dict(cartesian_max_abs=worst,eq171_sz=e1,eq171_quadrupole_sz=e2,diagonal=op.diagonal().tolist())


def orbital():
    labels,_,inv,_=projector('quark')
    ids=[l.id() for l in labels]
    spin=spin_polynomial()
    # Phi-averaged products for transverse and longitudinal directions.
    kernel=[]
    for u in (0.,1.):
        s=(1-u*u)*(spin[0,0]+spin[1,1])/2+u*u*spin[2,2]
        resp=np.zeros((16,4))
        resp[:,1]=s[3]
        resp[:,2]=s[1]
        resp[:,3]=s[2]
        kernel.append((inv@resp.ravel())[[ids.index('quark.g.30[0]'),ids.index('quark.h.31[0]')]])
    return np.array(kernel)


def integrate(order,rmax,cut):
    # Shift integration variable k to intrinsic l before integrating over all transverse momentum.
    # Azimuth integration leaves g1L and the trace-inclusive h1. pi dt extends to infinity.
    s,w=gauss(order,0.,1.)
    t=s/(1-s)
    grid=np.linspace(0.,1.,501)
    vals=bcr(grid[:,None],t[None,:],0.)[:,:,:,[1,3]]
    col=CubicSpline(grid,np.einsum('xtfc,t->xfc',vals,np.pi*w/(1-s)**2))
    r,dr=gauss(order,0.,rmax)
    u,du=gauss(order,-1.,1.)
    R=MA-MN+MODEL.separation
    edge=lambda z:(MA-np.hypot(R,z)+z)/MA
    mid=(MA-np.hypot(R,r))/MA
    a=orbital()
    def response(xA):
        lo=np.maximum(-1.,(np.maximum(edge(-cut),xA)-mid)*MA/r)
        hi=np.minimum(1.,(edge(cut)-mid)*MA/r)
        half=np.maximum(0.,hi-lo)/2
        z=lo[:,None]+half[:,None]*(1+u)
        y=mid[:,None]+r[:,None]*z/MA
        valid=half>0
        y=y[valid]
        z=z[valid]
        weight=(dr*r*r*2*np.pi*ho(r,MODEL.ap,True)*half)[valid,None]*du/y
        ang=a[0]+z[:,:,None]**2*(a[1]-a[0])
        return np.einsum('ru,ruc,rufc->fc',weight,ang,col(xA/y))
    edges=np.unique(np.r_[np.arange(0,1.90001,.05)/7,edge(cut)])
    edges=edges[edges<=edge(cut)]
    out=np.zeros((2,2,2))
    tail=out.copy()
    for lo,hi in zip(edges,edges[1:]):
        for x,wx in zip(*gauss(8,lo,hi)):
            v=wx*np.stack([response(x),x*response(x)])
            out+=v
            if lo>=1/7-1e-14:tail+=v
    return out,tail,response(.3/7)


def main():
    (OUT/'identities.json').write_text(json.dumps(identities(),indent=2)+'\n')
    rows=[]
    for order,rmax,cut in [(32,1.3,.85),(48,1.3,.85),(64,1.55,1.1)]:
        out,tail,point=integrate(order,rmax,cut)
        for n in (1,2):
            for f,fl in enumerate(('u_v','d_v')):
                for c,ch in enumerate(('g30','h31[0]')):
                    rows.append(dict(order=order,rmax=rmax,cutoff=cut,N=n,flavor=fl,channel=ch,
                                     moment=out[n-1,f,c],above_xbar_one=tail[n-1,f,c],collinear_at_xbar_030=point[f,c]))
    write('native_moments.csv',rows)


if __name__=='__main__':
    main()
