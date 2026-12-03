"""Numerical certification of the direct matrix path and spectral measure."""
from dataclasses import replace
import json,csv
import numpy as np
from sympy import Rational
from nuclear_model.impulse import calculate,project
from nuclear_model.inputs import AnalyticFixture,spin_matrices
from nuclear_model.spin import projector,joint,SIGMA,operators
from correlator_foundations import map_matrix
from .production import MODEL,OUT
from .convolution import direct,weighted,Fixture,Spectator,rotate
from .native import gluon_even
from .gluon_odd import odd

def validate():
    fixture=Fixture();grid=AnalyticFixture()
    rng=np.random.default_rng(811)
    out={};checks=[]
    for xx,kk in [(.12,.16),(.3,.45),(.72,1.2),(1.02,.80)]:
        for mode in ('frozen','smeared','recoil'):
            if mode=='frozen' and xx>1:continue
            m=replace(MODEL,mode=mode)
            for link in (1,-1):
                a=direct(xx,kk,m,fixture,(56,44,26),rmax=1.55,link=link)
                b=calculate(xx,kk,m,grid,'plus' if link==1 else 'minus',(114,12))[0]
                v=weighted(a,fixture.flavors);w=weighted(b,fixture.flavors)
                err=abs(v-w)/w[:,0,None]
                mask=abs(w)>1e-7*w[:,0,None]
                rel=np.max((abs(v-w)/np.maximum(abs(w),1e-300))[mask])
                eig=min(np.linalg.eigvalsh(joint(r,'gluon' if i==6 else 'quark'))[0]/w[i,0] for i,r in enumerate(a))
                checks.append(dict(xbar=xx,k=kk,mode=mode,link=link,max_abs_over_f00=err.max(),max_resolved_relative=rel,min_scaled_eigenvalue=eig))
    out['fixture']=checks
    # Compare individual operators before convolution with the legacy Hermitian construction.
    z=.24-.33j;inp=fixture(np.array([.27]),np.array([z]),MODEL,1)[0]
    op=np.einsum('fjb,bkl->fjkl',inp,SIGMA)
    out['constituent_operator_error']=float(abs(op-spin_matrices(grid,.27,z)[0]).max())
    # Recover harmonics without the kx-axis pseudoinverse, then interpolate to an unseen direction.
    n=16;phi=2*np.pi*np.arange(n)/n;angle=np.arctan2(4,3)
    mapping=[map_matrix(sp,Rational(3,5),Rational(4,5),1,route='helicity')[1] for sp in ('quark','gluon')]
    fourier=[];basis=[];minimum=[];neg={}
    for backend in (fixture,Spectator('quark',.3),Spectator('gluon')):
        for sign in (1,-1):
            samples=np.array([direct(.3,.45,MODEL,backend,(28,22,20),angle=t,link=sign) for t in phi])
            coeff=np.fft.fft(samples,axis=0)/n
            predicted=np.einsum('n,nfcj->fcj',np.exp(1j*np.fft.fftfreq(n)*n*angle),coeff).real
            ref=direct(.3,.45,MODEL,backend,(40,28,28),angle=angle,link=sign)
            v=weighted(samples[0],backend.flavors)
            for i,f in enumerate(backend.flavors):
                mat=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));rho=mat@mat.conj().T;rho/=rho.trace()
                coord=np.einsum('cij,ji->c',operators(),rho).real
                fourier.append(max(abs(coord@(ref[i]-predicted[i])))/v[i,0])
                sp='gluon' if f=='g' else 'quark'
                rec=np.array(mapping[int(f=='g')].tolist(),float)@(v[i]/projector(sp)[1])
                basis.append(max(abs(rec-ref[i].ravel()))/v[i,0])
                minimum.append(np.linalg.eigvalsh(joint(ref[i],sp))[0]/v[i,0])
    a=direct(.3,.45,MODEL,fixture)
    neg['omitted_transverse_recoil']=float(abs(a-direct(.3,.45,replace(MODEL,transverse_recoil=False),fixture)).max())
    neg['wrong_staple']=float(abs(a-direct(.3,.45,MODEL,fixture,link=-1)).max())
    class MissingInverseY(Fixture):
        def __call__(self,x,z,m,link):
            return super().__call__(x,z,m,link)*(.3/(7*x))[:,None,None,None]
    neg['omitted_inverse_y']=float(abs(a-direct(.3,.45,MODEL,MissingInverseY())).max())
    neg['wrong_gluon_basis']=float(abs(joint(a[6],'gluon')-joint(a[6],'quark')).max())
    mat=joint(a[0],'quark').reshape(2,4,2,4);neg['parton_transposition']=float(abs(mat-mat.transpose(2,1,0,3)).max())
    zero=weighted(direct(.3,0,MODEL,fixture),fixture.flavors)
    zero_k=max(abs(zero[i,[l.n>0 for l in projector('gluon' if f=='g' else 'quark')[0]]]).max()/zero[i,0] for i,f in enumerate(fixture.flavors))
    with (OUT/'small_k.csv').open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n');writer.writerow(['flavor','label','n','w_at_002','w_at_004','observed_power','mass_change_error'])
        small=[weighted(direct(.3,k,MODEL,fixture,(46,32,24)),fixture.flavors) for k in (.02,.04)]
        for i,fl in enumerate(fixture.flavors):
            ls,constants,_,_=projector('gluon' if fl=='g' else 'quark')
            for j,l in enumerate(ls):
                a0,a1=(v[i,j] for v in small)
                resolved=min(abs(a0),abs(a1))>2e-14*small[0][i,0]
                raw=a0/(constants[j]*(.02/6.533)**l.n)
                newraw=raw*(.938/6.533)**l.n
                test=constants[j]*(.02/.938)**l.n*newraw
                writer.writerow([fl,l.id(),l.n,a0,a1,np.log2(abs(a1/a0)) if resolved else '',abs(test-a0)])
    # Independent two-spinor active rotation.
    rerr=0.
    for _ in range(24):
        p=rng.normal(size=3)*.15;s=rng.normal(size=3)
        b=np.cross([0.,0.,1.],p);aa=.938+np.hypot(.938,np.linalg.norm(p))+p[2]
        u=(aa*SIGMA[0]-1j*np.einsum('i,ijk->jk',b,SIGMA[1:]))/np.hypot(aa,np.linalg.norm(b))
        rho=(SIGMA[0]+np.einsum('i,ijk->jk',s,SIGMA[1:]))/2
        ans=np.einsum('aij,ji->a',SIGMA,u@rho@u.conj().T).real
        alt=rotate(np.r_[1,s][None,:,None],p[None,:])[0,:,0]
        rerr=max(rerr,abs(ans-alt).max())
    out.update(fourier_random_state=max(fourier),all_coordinate_helicity_reconstruction=max(basis),
       nuclear_min_scaled_eigenvalue=min(minimum),forbidden_k_zero=zero_k,rotation_spinor_error=rerr,
       negatives=neg)
    (OUT/'certification.json').write_text(json.dumps(out,indent=1))
    assert max(c['max_abs_over_f00'] for c in checks)<=1e-8
    assert max(c['max_resolved_relative'] for c in checks)<.005
    assert max(fourier)<1e-7 and max(basis)<1e-7 and rerr<1e-13 and zero_k<1e-12
    assert min(neg.values())>1e-5 and out['constituent_operator_error']<1e-12
    print('PASS: direct matrices, fixture modes and staples, unseen-angle reconstruction, negative controls')
if __name__=='__main__':validate()
