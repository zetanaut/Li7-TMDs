"""Collinear number densities at one fixed scale, with explicit model scenarios."""
from functools import lru_cache
from pathlib import Path
import subprocess
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import beta

FLAVORS=('u','d','ubar','dbar','s','sbar','g','c','cbar','b','bbar')
IDS=(2,1,-2,-1,3,-3,21,4,-4,5,-5)
SWAP=[1,0,3,2,4,5,6,7,8,9,10]
TERMS=('number','helicity','worm_g','transversity','worm_h','upper_h','unpolarized_h','sivers','lower_g')
RATIOS=np.array([
    [.45,-.23,.03,-.03,-.03,-.03,.25],
    [.08,-.04,.015,-.015,0,0,.10],
    [.18,-.10,.015,-.015,0,0,0],
    [.06,-.03,.01,-.01,0,0,.10],
    [.04,-.02,.005,-.005,0,0,.10],
    [.06,.06,.03,.03,.03,.03,.25],
    [.07,-.07,.02,-.02,0,0,.10],
    [0,0,0,0,0,0,.10]])
REVISION='2d601943b003ab03d261d492b565c1ebf54d07cc'
Q0=2.49622

def fixture(x):
    x=np.asarray(x)
    uv=2*x**.3*(1-x)**4/beta(1.3,5)
    dv=x**.3*(1-x)**5/beta(1.3,6)
    sea=.025*x**(-.2)*(1-x)**7/beta(1.8,8)
    glu=(1-2*1.3/6.3-1.3/7.3-5*.025)*x**(-.2)*(1-x)**5/beta(1.8,6)
    f=np.stack((uv+sea,dv+sea,sea,sea,sea/2,sea/2,glu),axis=-1)
    return f,f*RATIOS[0]

class AnalyticFixture:
    name='analytic_fixture'
    flavors=FLAVORS[:7]
    def __call__(self,x):
        return fixture(x)

class JamGrid:
    name='pdf_gaussian'
    flavors=FLAVORS
    def __init__(self,repository,members=(0,)):
        self.repository=Path(repository)
        self.members=tuple(members)
        revision=subprocess.check_output(['git','-C',self.repository,'rev-parse','HEAD'],text=True).strip()
        if revision!=REVISION:
            raise ValueError(f'JAM checkout must be {REVISION}')
        self.curves=[]
        self.files=[]
        for kind in ('PDF','PPDF'):
            name=f'JAM22-{kind}_proton_nlo_pos'
            folder=self.repository/'lhapdf'/name
            self.files.append(folder/(name+'.info'))
            slices=[]
            for member in self.members:
                path=folder/f'{name}_{member:04}.dat'
                self.files.append(path)
                lines=path.read_text().split('---')[1].strip().splitlines()
                x=np.fromstring(lines[0],sep=' ')
                q=np.fromstring(lines[1],sep=' ')
                ids=list(map(int,lines[2].split()))
                grid=np.loadtxt(lines[3:]).reshape(len(x),len(q),len(ids))
                slices.append(grid[:,list(q).index(Q0),:][:,[ids.index(pid) for pid in IDS]])
            self.curves.append(PchipInterpolator(np.log(x),np.stack(slices,axis=1),axis=0,extrapolate=False))
        self.x=x
        paths=[str(p.relative_to(self.repository)) for p in self.files]
        subprocess.run(['git','-C',self.repository,'diff','--quiet','HEAD','--',*paths],check=True)

    def __call__(self,x):
        x=np.asarray(x)
        if np.any((x<self.x[0])|(x>self.x[-1])):
            raise ValueError('outside JAM x grid')
        return tuple(curve(np.log(x))/x[:,None,None] for curve in self.curves)

def amplitudes(backend,x,scenario):
    """Return (node, member, flavor, input) reduced amplitudes; natural scale lambda."""
    if scenario not in ('minimal','even','plus','minus'):
        raise ValueError('unknown input scenario')
    f,g=backend(x)
    if f.ndim==2:
        f,g=f[:,None,:],g[:,None,:]
    out=np.zeros((*f.shape,len(TERMS)))
    out[...,0]=f
    out[...,1]=g
    if scenario=='minimal':
        return out
    # A bounded perturbation of the diagonal source matrix wherever f >= |g|.
    # The signed expression is retained even at NLO grid violations.
    scale=f if backend.name=='analytic_fixture' else (f-abs(g))*.5
    out[...,:7,2:]=scale[...,:7,None]*RATIOS[1:].T
    sign={'plus':1,'minus':-1,'even':0}[scenario]
    out[...,7]*=sign
    out[...,:6,6]*=sign
    out[...,6,[4,5,8]]*=sign
    return out

def spin_matrices(backend,x,k_rel,scenario='plus',beta=.25,lam=.5,nucleon='p'):
    """Return one Hermitian 2x2 nucleon-spin operator for each F,G,ReH,ImH.

    Output axes are (member,flavor,projection,s,s'). Contract each operator
    with the nucleon spin density as trace(S @ operator).
    """
    from .spin import SIGMA
    if not 0<x<1 or beta<=0 or lam<=0 or nucleon not in ('p','n'):
        raise ValueError('invalid nucleon input')
    c=amplitudes(backend,np.array([x]),scenario)[0]
    if nucleon=='n':
        c=c[:,SWAP[:len(backend.flavors)]]
    n,g,gt,ht,hl,h2,hu,fs,low=np.moveaxis(c,-1,0)[...,None,None]
    q=complex(k_rel)/lam;d=np.exp(-abs(q)**2)
    unit,sx,sy,sz=SIGMA;sp=sx+1j*sy;sm=sx-1j*sy
    f=n*unit+fs*d*(q.imag*sx-q.real*sy)
    axial=g*sz+gt*d*(q.real*sx+q.imag*sy)
    flip=ht*sp+d*(hl*q*sz+.5*h2*q*q*sm-1j*hu*q*unit)
    flip[:,6]=d*(.5*hu[:,6]*q*q*unit-1j*(.5*hl[:,6]*q*q*sz+
              .5*low[:,6]*q*sp+.25*h2[:,6]*q**3*sm))
    adj=flip.conj().swapaxes(-1,-2)
    norm=np.exp(-abs(k_rel)**2/beta)/(np.pi*beta)
    return norm*np.stack([f,axial,(flip+adj)/2,(flip-adj)/(2j)],axis=2)
