"""Independent integrated number, momentum and local-multipole audits."""
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import roots_legendre
from dataclasses import replace
from .inputs import amplitudes
from .impulse import A,MA,MN,Model

def collinear(backend):
    lo=getattr(backend,'x',[0.])[0]
    def integrand(x):
        c=amplitudes(backend,np.array([x]),'plus')[0,0]
        return np.stack([c,x*c])
    v=quad_vec(integrand,lo,1,points=getattr(backend,'x',None),epsabs=1e-10)[0]
    return v

def spectral(a,model):
    # Independent radial and angular integration in d^3p, after azimuth average.
    r,wr=roots_legendre(120);r=(r+1)*.9;wr*=.9
    u,wu=roots_legendre(100);z=r[:,None]*u
    if model.mode=='frozen':
        y=np.full_like(z,1/A);valid=np.ones_like(z,bool)
    elif model.mode=='smeared':
        y=(1+z/MN)/A;valid=abs(z)<model.cutoff
    else:
        mr=MA-MN+model.separation
        y=(MA-np.hypot(mr,r)[:,None]+z)/MA;d=MA*(1-y)
        valid=abs((mr*mr-d*d)/(2*d))<model.cutoff
    w=(2*np.pi*wr*r*r*np.exp(-(r/a)**2)/(np.pi**1.5*a**3))[:,None]*wu
    w*=valid&(y>0)&(y<1)
    p=w*(2*r*r/(3*a*a))[:,None]
    # For Rzzz and Re A31 the azimuth-averaged Pauli spin has identical shape.
    octupole=p*(1-3*u*u)
    return np.array([[sum_.sum(),(sum_*y).sum()] for sum_ in (w,p,octupole)])

def sum_rules(backend,model):
    nc=collinear(backend)
    _,p,octupole=spectral(model.ap,model)
    s=spectral(model.ass,model)[0]
    npair=2*s+p;nn=2*s+2*p
    f=nc[0,:,0]
    # Up and down net valence in whole 7Li are 10 and 11.
    uv,dv=f[0]-f[2],f[1]-f[3]
    pairs=[(0,2),(1,3),(4,5)]
    if len(f)==11:pairs.extend([(7,8),(9,10)])
    tests={}
    for name,term,n,sign,weight in (('f20',0,1,-1,.5),('g30',1,1,1,1),
            ('h31',3,1,-1,1),('g30',1,2,-1,1),('h31',3,2,1,1)):
        tests[f'{name}_N{n}']=[float(weight*octupole[n-1]*(nc[n-1,i,term]+sign*nc[n-1,j,term]))
                               for i,j in pairs]
    # Tensor momentum sum over partons and the active proton contribution.
    mom=nc[1,:,0].sum()
    return dict(proton_count=npair[0],neutron_count=nn[0],mean_y_sum=npair[1]+nn[1],
        nucleon_momentum=mom,nuclear_momentum=(npair[1]+nn[1])*mom,
        nucleon_uv=uv,nucleon_dv=dv,nuclear_uv=npair[0]*uv+nn[0]*dv,
        nuclear_dv=npair[0]*dv+nn[0]*uv,total_f20_momentum=.5*octupole[1]*mom,
        octupole_spectral_moments=octupole.tolist(),local_quark_moments=tests,moment_flavors=[backend.flavors[i] for i,_ in pairs])

def momentum_above_one(backend,model):
    """Signed share of total nuclear plus momentum at 7*x_A > 1."""
    from scipy.integrate import cumulative_trapezoid
    x=np.linspace(.1,1,4001)
    f=backend(x)[0].reshape(len(x),-1).sum(axis=-1)
    integrated=cumulative_trapezoid((x*f)[::-1],x[::-1],initial=0)[::-1]*-1
    r,wr=roots_legendre(100);r=(r+1)*.9;wr*=.9
    u,wu=roots_legendre(96);pz=r[:,None]*u
    if model.mode=='frozen':return 0.
    if model.mode=='smeared':
        y=(1+pz/MN)/A;cut=abs(pz)<=model.cutoff
    else:
        mr=MA-MN+model.separation
        y=(MA-np.hypot(mr,r)[:,None]+pz)/MA;d=MA*(1-y)
        cut=abs((mr*mr-d*d)/(2*d))<=model.cutoff
    valid=cut&(A*y>1)&(y<1)
    lower=1/(A*y[valid])
    if lower.min()<x[0]:
        raise ValueError('tail integral exceeds tabulation')
    w=np.zeros_like(y);w[valid]=y[valid]*np.interp(lower,x,integrated)
    gauss=lambda a:np.exp(-(r/a)**2)/(np.pi**1.5*a**3)
    # Sum over every flavor is invariant under the proton/neutron swap.
    density=4*gauss(model.ass)+3*2*r*r/(3*model.ap**2)*gauss(model.ap)
    return float((2*np.pi*wr*r*r*density)@w@wu)
