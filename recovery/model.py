"""Restricted PVGlue20g1V replica 11. Phase II's full-vertex tables stay literal."""
import numpy as np
from phase2.native import M, masses
from phase2.convolution import pauli

IDS=('R1-tree-v1','R1-Sivers-v1','R1-Eq42-v1','R1-Table7-v1')

def pd2(L,t):
    """P+ D2 from Appendix A; series around t=0 avoids subtractive cancellation."""
    u=t/L
    v=np.maximum(u,.001)
    bracket=(1-2/v)/(4+v)**2+8*(v+1)*np.arcsinh(np.sqrt(v)/2)/(v**1.5*(4+v)**2.5)
    # Integral of alpha(1-alpha) [1+u alpha(1-alpha)]^-3, through u^3.
    series=1/6-u/10+3*u*u/70-u**3/63
    return -np.where(u<.001,series,bracket)/(8*np.pi*L**3)

def radial(x,t,order=48):
    x,t=np.broadcast_arrays(x,t)
    x=x[...,None];t=t[...,None]
    X,w=masses(order,True);s=1-x;d=X-M*s
    L=x*X**2+s*(.384**2-x*M*M)
    k1=1.28
    even=w*k1*k1*s*s/((2*np.pi)**3*(t+L)**4)
    f=x*(d*d+t)+2*t*s/x
    g=t*(2-x)+x*d*d
    gt=-2*M*d*s
    hu=4*M*M*s/x
    loop=w*.57583*k1**3*s**4*pd2(L,t)/((2*np.pi)**3*(t+L)**2)
    return np.stack([arr.sum(axis=-1) for arr in (even*f,even*g,even*gt,even*hu,
                    -48*M*s*d*loop,-96*M*(M-X*s)*loop,-96*M*d*loop)],axis=-1)

class Restricted:
    flavors=('g',)*4
    swap=list(range(4))
    def __init__(self,order=48):self.order=order
    def __call__(self,x,z,model,link):
        f,g,gt,hu,fs,h_eq,h_tab=radial(x,abs(z)**2,self.order).T
        a=np.zeros((len(x),4,9))
        for j,arr in [(0,f),(1,g),(2,-gt),(6,hu)]:a[:,:,j]=arr[:,None]
        a[:,1:,7]=link*fs[:,None]
        # Eq.23 projector, Euclidean axes eps^(p S)=px Sy-py Sx.
        # Manuscript Hxx+iHxy = +i h1 q S+/2 in the restricted source.
        a[:,2,8]=-link*h_eq
        a[:,3,8]=-link*h_tab
        return pauli(a,z/M,range(4))
