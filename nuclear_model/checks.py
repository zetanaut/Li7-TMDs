"""Independent analytic and direct numerical checks for the nuclear_model profile."""
from dataclasses import replace
from functools import lru_cache
import numpy as np
from scipy.integrate import quad,quad_vec
from scipy.special import roots_legendre
from sympy import Rational
from correlator_foundations import map_matrix
from spin_foundations import cartesian
from .spin import SIGMA,operators,density,joint,projector
from .inputs import AnalyticFixture,fixture,RATIOS,FLAVORS,TERMS
from .impulse import A,MA,MN,Model,calculate,project

@lru_cache
def tensors():
    j,q,o,*_=cartesian()
    return [np.array([np.array(v,complex) for v in block]) for block in (j,q.values(),o.values())]

def moments(rho):
    j,q,o=tensors()
    return [np.einsum('ij,aji->a',rho,t).real.reshape(shape)
            for t,shape in zip((j,q,o),((3,),(3,3),(3,3,3)))]

def npol(p,rho):
    s,t,r=moments(rho)
    p2=np.sum(p*p,axis=-1)
    n=p2-np.einsum('...i,ij,...j->...',p,t,p)
    pol=(.8*p2[...,None]*s-.4*p*(p@s)[...,None]-
         2*np.einsum('ijk,...j,...k->...i',r,p,p))
    return n,pol

def direct(xbar,k,phi,model,rho,melosh=False):
    """Adaptive spherical-radial integral, explicit spin tensors and intrinsic momentum."""
    u,wu=roots_legendre(26)
    az=2*np.pi*np.arange(28)/28
    polar=np.sqrt(1-u*u)[:,None]*np.exp(1j*az)
    unit=np.stack([polar.real,polar.imag,np.broadcast_to(u[:,None],polar.shape)],axis=-1)
    nshape,pshape=npol(unit,rho)
    def radial(r):
        p=unit*r
        pt=p[...,0]+1j*p[...,1];pz=p[...,2]
        if model.mode=='frozen':
            y=np.full(pz.shape,1/A);valid=np.ones(pz.shape,bool)
        elif model.mode=='smeared':
            y=(1+pz/MN)/A;valid=abs(pz)<model.cutoff
        else:
            mr=MA-MN+model.separation
            y=(MA-np.hypot(mr,r)+pz)/MA
            d=MA*(1-y)
            valid=abs((mr**2-d*d)/(2*d))<model.cutoff
        valid &= (y>xbar/A)&(y<1)
        xn=np.divide(xbar,A*y,out=np.ones_like(y),where=valid)
        q=(k*np.exp(1j*phi)-xn*pt)/model.lam
        fp=fixture(xn)[0];fn=fp[...,[1,0,3,2,4,5,6]]
        gauss=lambda a:np.exp(-(r/a)**2)/(np.pi**1.5*a**3)
        ps=2*r*r/(3*model.ap**2)*gauss(model.ap)
        number=ps*(nshape[...,None]*fp+2*fn)+2*gauss(model.ass)*(fp+fn)
        pol=ps*pshape
        if melosh:
            alpha=MN+np.hypot(MN,r)+pz
            axis=np.stack([-p[...,1],p[...,0],np.zeros_like(pz)],axis=-1)
            b2=np.sum(axis*axis,axis=-1)
            pol=(((alpha**2-b2)[...,None]*pol+2*axis*np.sum(axis*pol,axis=-1)[...,None]+
                  2*alpha[...,None]*np.cross(axis,pol))/(alpha**2+b2)[...,None])
        z=pol[...,2,None]*fp
        t=(pol[...,0]+1j*pol[...,1])[...,None]*fp
        q=q[...,None]; damp=np.exp(-abs(q)**2)
        gl,gt,ht,hl,h2,hu,fs,low=RATIOS
        f=number+fs*damp*(t.conj()*q).imag
        g=gl*z+gt*damp*(t.conj()*q).real
        h=ht*t+damp*(hl*z*q+.5*h2*t.conj()*q*q-1j*hu*number*q)
        qg=q[...,0]
        h[...,6]=damp[...,0]*(.5*hu[6]*number[...,6]*qg**2-1j*(
            .5*hl[6]*z[...,6]*qg**2+.5*low[6]*t[...,6]*qg+.25*h2[6]*t[...,6].conj()*qg**3))
        measure=(wu[:,None]*2*np.pi/len(az)*r*r*np.where(valid,1/y,0)*
                 np.exp(-abs(qg*model.lam)**2/model.beta)/(np.pi*model.beta))
        return np.einsum('ab,abfc->fc',measure,np.stack([f,g,h.real,h.imag],axis=-1))
    return quad_vec(radial,0,1.6,epsabs=1e-10,epsrel=1e-10)[0]

def checks():
    backend=AnalyticFixture();model=Model(mode='frozen');x=.3;k=.51;a=model.ap
    rng=np.random.default_rng(316)
    worst=0;direct_error=0;rotation=0;mineig=1e8
    phi=np.arctan2(4,3)
    for mode in ('frozen','smeared','recoil'):
        m=replace(model,mode=mode)
        ans=calculate(x,k,m,backend,order=(72,10))[0]
        rotated=calculate(x,k,m,backend,order=(72,10),azimuth=phi)[0]
        for _ in range(2):
            mat=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
            rho=mat@mat.conj().T;rho/=rho.trace()
            p=rng.normal(size=3)*a
            n,P=npol(p,rho)
            ref=np.r_[n,P]*2/(3*a*a)*np.exp(-p@p/a**2)/(np.pi**1.5*a**3)
            worst=max(worst,max(abs(np.einsum('aij,ji->a',SIGMA,density(p,rho,a))-ref)))
            coord=np.einsum('aij,ji->a',operators(),rho).real
            observed=np.einsum('c,fcb->fb',coord,rotated)
            direct_error=max(direct_error,np.max(abs(direct(x,k,phi,m,rho)-observed)))
        for f in (0,6):
            species='gluon' if f==6 else 'quark'
            _,const,inv,_=projector(species)
            _,mapping=map_matrix(species,Rational(3,5),Rational(4,5),1,route='helicity')
            predicted=np.array(mapping.tolist(),float)@(inv@ans[f].ravel()/const)
            rotation=max(rotation,max(abs(predicted-rotated[f].ravel())))
            mat=joint(rotated[f],species)
            np.testing.assert_allclose(mat,mat.conj().T,atol=1e-13)
            mineig=min(mineig,np.linalg.eigvalsh(mat)[0]/ans[f,0,0])
            reduced=np.einsum('ji,aibj->ab',rho,mat.reshape(2,4,2,4))
            assert np.max(abs(reduced-reduced.T))>1e-5
            # Swapping the parton ordering flips the measured imaginary off-diagonal.
            expected=-observed[f,1]/2 if f==6 else -observed[f,3]/2
            np.testing.assert_allclose(reduced[1,0].imag,expected,atol=2e-14)
    assert worst<1e-11 and direct_error<2e-8 and rotation<1e-11 and mineig>0
    # Equation (88), rho = I/4 +/- beta X3 along z.
    op=operators();octop=op[9];states=[np.eye(4)/4+s*.13*octop for s in (-1,1)]
    assert min(np.linalg.eigvalsh(states[0]))>0
    coords=np.einsum('sij,cji->sc',states,op).real
    assert abs(coords[1,9]-coords[0,9])>.1
    np.testing.assert_allclose(np.delete(coords[1]-coords[0],9),0,atol=1e-15)
    # Independent Gaussian formulae for the two highest branches.
    W=model.beta+x*x*a*a
    def g30(k):
        mu=x*a*a*k/W
        return A*fixture(x)[1]*np.exp(-k*k/W)/(np.pi*W)*2/(3*a*a)*(mu*mu+a*a*model.beta/W-a*a)
    g_error=0;upper_error=0
    for k in (0.,.02,.51,np.sqrt(W),1.3):
        vals=project(calculate(x,k,model,backend,order=(48,8)))[0]
        for f,power in ((0,2),(6,3)):
            labels=projector('gluon' if f==6 else 'quark')[0]
            idx=lambda ch,m,n:next(i for i,l in enumerate(labels) if (l.K,l.m,l.channel,l.n)==(3,m,ch,n))
            g_error=max(g_error,abs(vals[f,idx('g',0,0)]-g30(k)[f]))
            b=1/(1/model.beta+1/model.lam**2);w=b+x*x*a*a;mu=x*a*a*k/w
            exact=(-.5*2/(3*a*a)*A*fixture(x)[0][f]*RATIOS[4,f]*
                   (.25 if f==6 else .5)*b/model.beta*np.exp(-k*k/w)/(np.pi*w)*
                   mu**2*((k-x*mu)/model.lam)**power)
            upper_error=max(upper_error,abs(vals[f,idx('h',3,power+2)]-exact))
            if k==.51:
                # Wrong dual reverses the gluon result. Removing recoil sets mu=0.
                assert abs(exact)>1e-9
    assert g_error<2e-13 and upper_error<2e-15
    assert abs(quad(lambda k:2*np.pi*k*g30(k)[0],0,4)[0])<1e-12
    plus,minus,even=[project(calculate(.3,.5,Model(),backend,s))[0] for s in ('plus','minus','even')]
    for f in range(7):
        labels=projector('gluon' if f==6 else 'quark')[0]
        parity=np.array([(-1)**(l.K if l.channel=='f' or (f==6 and l.channel=='h') else l.K+1) for l in labels])
        np.testing.assert_allclose(plus[f],minus[f]*parity,atol=1e-13)
        np.testing.assert_allclose(even[f,parity==-1],0,atol=1e-13)
    return dict(CG_absolute=worst,direct_complex_state_absolute=direct_error,rotation_absolute=rotation,
        frozen_g30_absolute=g_error,upper_q4_g5_absolute=upper_error,min_source_eigenvalue_over_f00=mineig,
        frozen_g30_node_GeV=float(np.sqrt(W)),frozen_integral=float(quad(lambda k:2*np.pi*k*g30(k)[0],0,4)[0]))

def physical_checks(backend,model):
    from .inputs import spin_matrices
    result={}
    for b in (backend,AnalyticFixture()):
        smallest=1.;tested=0;outside=0
        for x in (.02,.3,.6,.85,.99):
            f,g=b(np.array([x]));f=f.reshape(-1);g=g.reshape(-1)
            for q in (.0,.3+.25j,.2+.7j):
                for sc in ('even','plus','minus'):
                    mats=spin_matrices(b,x,q,sc)[0]
                    for j in range(len(f)):
                        basis=SIGMA[[0,2,3,1]].copy() if j==6 else SIGMA[[0,3,1,2]].copy()
                        basis[1 if j==6 else 3]*=-1
                        M=np.einsum('bij,bkl->ikjl',basis,mats[j]).reshape(4,4)/2
                        np.testing.assert_allclose(M,M.conj().T,atol=1e-14)
                        if f[j]<abs(g[j]):
                            outside+=1;continue
                        eig=np.linalg.eigvalsh(M)[0]/max(1e-30,np.trace(M).real)
                        smallest=min(smallest,eig);tested+=1
        assert smallest>=-1e-12 and tested>0
        result[b.name]=dict(positive_domain_cases=tested,signed_outside_domain_cases=outside,
                            min_normalized_joint_eigenvalue=smallest)
    states=[np.eye(4)/4+sign*.13*operators()[9] for sign in (-1,1)]
    delta=np.trace((states[1]-states[0])@operators()[9]).real
    result['spin_rotation_fixture']={}
    for rotate in (False,True):
        pair=[direct(.3,.45,0,model,rho,melosh=rotate) for rho in states]
        result['spin_rotation_fixture'][str(rotate)]=((pair[1]-pair[0])[:,1]/delta).tolist()
    result['recoil_diagnostics']={}
    for mode in ('recoil','frozen','smeared'):
        for trans in (True,False):
            m=replace(model,mode=mode,transverse_recoil=trans)
            tab=project(calculate(.3,.45,m,backend))[0]
            result['recoil_diagnostics'][f'{mode}_{trans}']={
                fl:dict(g30=tab[i,18],f00=tab[i,0],highest=tab[i,-1]) for i,fl in enumerate(backend.flavors)}
    result['targeted_branches']={}
    for x,k in ((.02,.02),(.3,.45),(.85,1.5),(1.15,.25)):
        seq=[project(calculate(x,k,model,backend,'plus',o))[0] for o in ((24,4),(40,6),(64,10))]
        for f,m,n in ((6,2,0),(6,3,1),(6,3,5),(0,3,4)):
            labels,c,*_=projector('gluon' if f==6 else 'quark')
            idx=next(i for i,l in enumerate(labels) if (l.K,l.m,l.channel,l.n)==(3,m,'h',n))
            vals=[s[f,idx] for s in seq]
            raw=vals[-1]/(c[idx]*(k/MA)**n)
            np.testing.assert_allclose(raw*(MN/MA)**n*c[idx]*(k/MN)**n,vals[-1],atol=1e-23,rtol=1e-14)
            result['targeted_branches'][f'{x},{k},{labels[idx].id()}']=vals
    result['independent_lower_branches']={}
    ops=operators(); gram=np.einsum('aij,bji->ab',ops,ops).real
    dual=np.einsum('ab,bij->aij',np.linalg.inv(gram),ops)
    center=np.eye(4)/4
    reference=direct(.3,.45,0,model,center)
    predicted=project(calculate(.3,.45,model,AnalyticFixture(),order=(72,10)))[0,6]
    for m,offset,slot in ((2,12,26),(3,14,30)):
        components=[]
        for index in (offset,offset+1):
            rho=center+.05*dual[index]
            assert np.linalg.eigvalsh(rho)[0]>0
            delta=(direct(.3,.45,0,model,rho)-reference)/.05
            components.append(delta[6,2]+1j*delta[6,3])
        observed=(1j*components[0]+components[1]).real/2
        assert projector('gluon')[0][slot].n==abs(m-2)
        np.testing.assert_allclose(observed,predicted[slot],atol=4e-10,rtol=3e-6)
        result['independent_lower_branches'][str(m)]=dict(direct=observed,conditional=predicted[slot])
    return result
