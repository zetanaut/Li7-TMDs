"""Independent raw Dirac traces, arbitrary-azimuth tests, and nuclear checks."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import json
import numpy as np
from pathlib import Path
from scipy.special import roots_legendre
from central_pauli import fixed_mass, CentralPauli, M, GS, CUT, K1
from recovery.model import Restricted
from phase2.production import MODEL
from phase2.convolution import direct,weighted
from nuclear_model.spin import projector, joint, SIGMA

# Direct raw traces; no Feynman-parameter integrals or symbolic polynomials.
eye=np.eye(4);s=SIGMA[1:];zero=np.zeros((2,2))
g=np.array([np.diag([1,1,-1,-1]),*[np.block([[zero,q],[-q,zero]]) for q in s]])
g5=1j*g[0]@g[1]@g[2]@g[3];gp=(g[0]+g[3])/np.sqrt(2)
def slash(plus,minus,x,y):
    return ((g[0]-g[3])*np.asarray(plus)[...,None,None]+(g[0]+g[3])*np.asarray(minus)[...,None,None])/np.sqrt(2)-g[1]*np.asarray(x)[...,None,None]-g[2]*np.asarray(y)[...,None,None]

def trace_at(x,t,X,cP,angle,n=48):
    rem=1-x;L=x*X**2+rem*(CUT**2-x*M*M)
    p=np.sqrt(t)*np.array([np.cos(angle),np.sin(angle)])
    a,w=roots_legendre(n);u=(a+1)/2;r=np.sqrt(L)*u/(1-u);dr=w/2*np.sqrt(L)/(1-u)**2
    phi=np.arange(2*n)*np.pi/n
    lx=(r[:,None]*np.cos(phi)).ravel();ly=(r[:,None]*np.sin(phi)).ravel();px=p[0]+lx;py=p[1]+ly
    wt=np.broadcast_to((dr*r)[:,None]/(8*np.pi*n),(n,2*n)).ravel()/((lx*lx+ly*ly+L)*(px*px+py*py+L))**2
    P=slash(1,M*M/2,0,0);R=slash(rem,(X*X+t)/(2*rem),-p[0],-p[1]);R2=slash(rem,(X*X+px*px+py*py)/(2*rem),-px,-py)
    l=R-R2;V=[K1*(g[i+1]-gp*p[i]/x) for i in range(2)];U=[K1*(g[i+1]-gp*pj[:,None,None]/x) for i,pj in enumerate([px,py])]
    central=(R+X*eye)@(K1*gp-cP*(gp@l-l@gp)/(4*M))@(R2+X*eye)
    factor=-12*x*GS*rem**4/((2*np.pi)**3*(t+L)**2)
    output=[]
    for spin in (-g[1],-g[2],slash(1/M,-M/2,0,0)):
        init=(P+M*eye)@g5@spin
        a=np.array([[wt@np.trace(init@V[j]@central@U[i],axis1=-2,axis2=-1).imag for j in range(2)] for i in range(2)])
        a=(a+a.T)/2*factor;output.append([np.trace(a)/2,(a[0,0]-a[1,1])/2,a[0,1]])
    return np.array(output).T

def predicted(x,t,X,cP,angle):
    _,di,pa=fixed_mass(np.array(x),np.array(t),np.array(X),96)
    fy,hx,hy,hz=di+cP*pa;c=np.cos(angle);s=np.sin(angle);phase=np.exp(2j*angle)
    H=phase*np.array([1j*c*hx-s*hy,1j*s*hx+c*hy,1j*hz]);return np.stack(([-s*fy,c*fy,0],H.real,H.imag))

def main():
    maxerr=0.;maxrel=0.;n=0
    for x,t,X in [(.001,.2,1.8),(.1,.1,1.1),(.3,.21,1.4),(.45,.05,.98),(.65,.8,2.1)]:
        for cP in (0.,.414,-.207):
            for angle in (0.,.47,1.3):
                a=trace_at(x,t,X,cP,angle,64);b=predicted(x,t,X,cP,angle)
                e=np.max(abs(a-b));sc=max(np.max(abs(a)),1e-30);maxerr=max(maxerr,e);maxrel=max(maxrel,e/sc);n+=1
                np.testing.assert_allclose(a,b,atol=2e-10*max(1,sc),rtol=2e-9)
    x=np.array([.1,.3,.45]);z=np.array([.3+.2j,-.4+.1j,.21-.31j]);b=CentralPauli()(x,z,MODEL,1);r=Restricted()(x,z,MODEL,1)
    baseline=np.max(abs(b[:,1]-r[:,3]));np.testing.assert_allclose(b[:,1],r[:,3],atol=1e-12);np.testing.assert_allclose(b[:,0],r[:,0],atol=1e-12)
    plus=direct(.3,.45,MODEL,CentralPauli(),(36,24,24));minus=direct(.3,.45,MODEL,CentralPauli(),(36,24,24),link=-1)
    w=weighted(plus,('g',)*4);wm=weighted(minus,('g',)*4);labels=projector('gluon')[0]
    # Tree is link invariant; independent odd pieces change sign, including all nuclear K.
    np.testing.assert_allclose(plus[0],minus[0],atol=1e-12)
    np.testing.assert_allclose(plus[2],-minus[2],atol=1e-12)
    np.testing.assert_allclose(plus[3]+minus[3],2*plus[0],atol=1e-12)
    np.testing.assert_allclose(plus[3],plus[1]+.414*plus[2],atol=1e-12)
    # Check span at k along x; residual is from independent forward reconstruction.
    design=projector('gluon')[3];res=float(np.max(abs(w@design.T-plus.reshape(4,-1))))
    np.testing.assert_allclose(w@design.T,plus.reshape(4,-1),atol=1e-11)
    from correlator_foundations import map_matrix
    from phase2.convolution import Spectator
    from sympy import Rational
    angular={};reversal={}
    for sp,b in [('gluon',CentralPauli()),('quark',Spectator('quark',.3))]:
        a=direct(.3,.45,MODEL,b,(36,24,24));v=weighted(a,b.flavors)
        r=direct(.3,.45,MODEL,b,(44,30,32),angle=np.arctan2(4,3))
        D=np.array(map_matrix(sp,Rational(3,5),Rational(4,5),1,route='helicity')[1].tolist(),float)
        p=(v/projector(sp)[1])@D.T;sc=np.max(abs(a))
        angular[sp]=float(np.max(abs(p-r.reshape(len(b.flavors),-1)))/sc)
        u=weighted(direct(.3,.45,MODEL,b,(36,24,24),link=-1),b.flavors)
        signs=np.array([(-1)**l.K if l.channel=='f' or (sp=='gluon' and l.channel=='h') else (-1)**(l.K+1) for l in projector(sp)[0]])
        reversal[sp]=float(np.max(abs(u-v*signs))/sc)
        assert angular[sp]<1e-10 and reversal[sp]<1e-11
    d={'arbitrary_azimuth_scaled_error':angular,'coefficient_link_reversal_scaled_error':reversal,'fixed_mass_cases':n,'max_fixed_mass_abs_error':maxerr,'max_fixed_mass_scaled_error':maxrel,'restricted_backend_abs_error':float(baseline),'nuclear_reconstruction_abs_error':res,'link_reversal_and_linearity':'pass'}
    print(json.dumps(d,indent=2));Path('octupole/extension_validation.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':main()
