"""Independent polar integration, source projectors and light-front amplitude checks."""
import csv,json
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.special import roots_legendre
from phase2.native import M,DIQUARKS,coupling
from phase2.gluon_odd import combined
from phase2.convolution import SIGMA,Spectator
from phase2.production import MODEL
from .model import radial,pd2
from .check_restricted_gluon import restricted_eqs

OUT=Path('results/phase2_recovery')
def polar(L,t,n=144):
    a,w=roots_legendre(n);u=(1+a)/2
    r=np.sqrt(L)*u/(1-u);dr=w/2*np.sqrt(L)/(1-u)**2
    phi=np.arange(2*n)*2*np.pi/(2*n)
    lx=r[:,None]*np.cos(phi);ly=r[:,None]*np.sin(phi)
    z=lx/np.sqrt(t);v=(lx*lx+ly*ly)/t
    measure=(dr*r)[:,None]/(8*np.pi*n)
    return lx,ly,z,v,measure
def direct_masters(L,t):
    lx,ly,z,v,weight=polar(L,t)
    weight=weight/((t*v+L)*((lx+np.sqrt(t))**2+ly*ly+L))**2
    return np.array([np.sum(weight*num) for num in (1,z,z*z,v,z*v,v*v,z*z*v,z**3)])
def param(L,t):
    a,w=roots_legendre(80);a=(1+a)/2;w=w*a*(1-a)/(16*np.pi)
    c=L+a*(1-a)*t
    I=2*w/c**3;J=w/(t*c*c);K=2*w/(t*t*c)
    return np.array([np.sum(q) for q in (I,-a*I,a*a*I+J/2,a*a*I+J,-a**3*I-2*a*J,
                                        a**4*I+4*a*a*J+K,a**4*I+3.5*a*a*J+K/2,-a**3*I-1.5*a*J)])
def bcr_gram(x,z):
    result=[]
    for i,(mass,cut,_) in enumerate(DIQUARKS):
        s=1-x;t=abs(z)**2;B=.3+x*M
        L=x*mass**2+s*cut**2-x*s*M**2
        factor=coupling(i)*s**3/(2*(2*np.pi)**3*(t+L)**4)
        amps=[np.array([[B,z.conjugate()],[-z,B]])] if i==0 else [
            np.array([[z.conjugate()/s,0],[B,-x*z.conjugate()/s]]),
            np.array([[-x*z/s,-B],[0,z/s]])]
        result.append(factor*sum(np.outer(a.conj().ravel(),a.ravel()) for a in amps))
    return np.stack((result[0]+result[1],result[2]))
def source(ops,gluon):
    basis=SIGMA[[0,2,3,1] if gluon else [0,3,1,2]].copy();basis[1 if gluon else 3]*=-1
    return np.einsum('...ab,auv,bij->...uivj',ops,basis,SIGMA).reshape(*ops.shape[:-2],4,4)/2
def main():
    rows=[]
    for L,t in [(0.14,.02),(.37,.21),(.18,1.2),(1.6,.11)]:
        d=direct_masters(L,t);p=param(L,t)
        np.testing.assert_allclose(d,p,rtol=2e-11)
        np.testing.assert_allclose(d[1],-d[0]/2,rtol=1e-12)
        np.testing.assert_allclose(direct_masters(4*L,4*t),d/64,rtol=2e-12)
        rows.extend((L,t,i+1,a,b,abs(a/b-1)) for i,(a,b) in enumerate(zip(d,p)))
    with (OUT/'loop_masters.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['L2','t','master','Pplus_D_polar','Pplus_D_parameter','relative_error']);w.writerows(rows)
    raw=json.loads(Path('phase2/pvglue24.json').read_text());x,X,m,p=sp.symbols('x X M p')
    expected={2:-48*m*(1-x)*(X-m*(1-x)),66:-96*m*(X-m*(1-x)),129:96*m*m*(1-x),0:0,64:0}
    for i,v in expected.items():assert sp.simplify(sp.sympify(raw[i])-v)==0
    for j in range(4):
        for l in range(8):
            if not(j<2 and l==1):assert sp.sympify(raw[j*64+l*2])==0
    audit=[];gram_max=0.
    for xx,z in [(.10,.2+.3j),(.3,.45+.11j),(.45,-.5+.36j)]:
        for alpha in [0,.3]:
            op=Spectator('quark',alpha)(np.array([xx]),np.array([z]),MODEL,1)[0]
            mat=source(op,False);gram=bcr_gram(xx,z)
            if not alpha:gram_max=max(gram_max,np.max(abs(mat-gram)));np.testing.assert_allclose(mat,gram,atol=2e-14)
            for fl,v in zip(('u','d'),mat):audit.append((xx,z.real,z.imag,alpha,fl,np.linalg.eigvalsh(v)[0]))
    with (OUT/'bcr_source.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['xN','lx','ly','alpha','flavor','source_min_eigenvalue']);w.writerows(audit)
    for xx in [.001,.01,.1,.3,.6]:
        for tt in [.02,.1,.5]:
            np.testing.assert_allclose(radial(xx,tt,96)[4:],restricted_eqs(xx,tt),rtol=1e-10)
    # Direct quark-target cut Dq (unsquared propagators); the angular numerator cancels its IR pole.
    qrows=[]
    for xx,tt in [(.25,.04),(.5,.2)]:
        mq=.45;L=xx**2*mq**2
        lx,ly,z,v,wt=polar(L,tt,220)
        dq=np.sum(wt*z/(tt*v*((lx+np.sqrt(tt))**2+ly*ly+L)))
        ref=-np.log1p(tt/L)/(8*np.pi*tt)
        np.testing.assert_allclose(dq,ref,rtol=1e-9)
        fs=-8*np.pi*dq*.57583**4/(2*np.pi)**4*mq**2*xx*(1-xx)/(tt+L)
        qrows.append([xx,tt,dq,ref,fs,2*fs/(1-xx)])
    with (OUT/'quark_target.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['xN','t','Pplus_Dq_direct','Pplus_Dq_log','Eq40','Eq45']);w.writerows(qrows)
    print('Masters, quark target, restricted variants and BCR Gram passed. Maximum Gram discrepancy',gram_max)
if __name__=='__main__':main()
