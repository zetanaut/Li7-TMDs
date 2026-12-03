"""Fixed-mass cut numerator of Eq.13 projected with Eqs.21-24; report ratios."""
import csv
import numpy as np
from phase2.native import M
from phase2.gluon_odd import combined
from .checks import OUT,polar,direct_masters

eye=np.eye(4)
s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
g=np.array([np.diag([1,1,-1,-1]),*[np.block([[np.zeros((2,2)),q],[-q,np.zeros((2,2))]]) for q in s]])
g5=1j*g[0]@g[1]@g[2]@g[3]
gp=(g[0]+g[3])/np.sqrt(2)
def slash(plus,minus,x,y):
    return ((g[0]-g[3])*np.asarray(plus)[...,None,None]+
            (g[0]+g[3])*np.asarray(minus)[...,None,None])/np.sqrt(2)-g[1]*np.asarray(x)[...,None,None]-g[2]*np.asarray(y)[...,None,None]

def trace(x,t,X,k1,k2,cut):
    p=np.sqrt(t);rem=1-x
    L=x*X**2+rem*(cut**2-x*M*M)
    lx,ly,_,_,wt=polar(L,t,32)
    lx,ly=lx.ravel(),ly.ravel();px=p+lx;py=ly
    wt=np.broadcast_to(wt,(32,64)).ravel()/((lx*lx+ly*ly+L)*((px*px+py*py)+L))**2
    P=slash(1,M*M/2,0,0)
    R=slash(rem,(X*X+t)/(2*rem),-p,0)
    R2=slash(rem,(X*X+px*px+py*py)/(2*rem),-px,-py)
    l=R-R2
    def vertex(v,k,adj=False):
        return k1*v+ (1 if adj else -1)*k2*(v@k-k@v)/(4*M)
    V=[vertex(g[i+1]-gp*pj/x,P-R,True) for i,pj in enumerate([p,0])]
    U=[vertex(g[i+1]-gp*pj[:,None,None]/x,P-R2) for i,pj in enumerate([px,py])]
    central=(R+X*eye)@vertex(gp,l)@(R2+X*eye)
    def tensor(S):
        init=(P+M*eye)@g5@S
        a=np.array([[wt@np.trace(init@V[j]@central@U[i],axis1=-2,axis2=-1).imag for j in range(2)] for i in range(2)])
        return (a+a.T)/2
    # Sx=Sy=1/sqrt(2), p=(sqrt(t),0), eps^(p S)=p Sy.
    a=tensor(-(g[1]+g[2])/np.sqrt(2))
    eps=p/np.sqrt(2)
    fs=-M*np.trace(a)/(2*eps)
    lin=M*np.sum(np.array([[-3,-1],[-1,3]])*a)/(2*eps)
    upper=-M**3*np.sum(np.array([[-1,-1],[-1,1]])*a)/(t*eps)
    # Eq.24, epsilon^(12)=+1, epsilon^i_j=-epsilon^(ij), transverse STF.
    long=tensor(slash(1/M,-M/2,0,0))
    hl=M*M*long[0,1]/t
    return np.array([fs,lin,hl,upper])
def audit():
    rows=[]
    for x,t,X in [(.1,.1,1.1),(.3,.21,1.4),(.45,.05,.98)]:
        for k1,k2,cut in [(1.28,0.,.384),(1.46,.414,.448)]:
            L=x*X**2+(1-x)*(cut**2-x*M*M)
            cf=np.array(combined(k1,k2)(x,np.sqrt(t),X,M)).reshape(4,8)
            table=cf@direct_masters(L,t)
            v=trace(x,t,X,k1,k2,cut)
            if k2 == 0:
                np.testing.assert_allclose(v[1:]/v[0], [2/(1-x), 0, 0], atol=5e-12)
            eq=2*(M-X*(1-x))/((1-x)*(X-M*(1-x)))
            rows.append([x,t,X,k2,*list(v[1:]/v[0]),*list(table[1:]/table[0]),eq if k2==0 else ''])
    with (OUT/'fixed_mass_trace.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['xN','t','MX','kappa2','trace_h1_over_FS','trace_hL_over_FS','trace_hT_over_FS','table_h1_over_FS','table_hL_over_FS','table_hT_over_FS','eq42_over_eq32']);w.writerows(rows)
if __name__=='__main__':audit()
