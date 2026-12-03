"""PVGlue24 full-vertex f-type radial candidate from the printed appendix."""
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.special import roots_legendre
from .native import M,masses

@lru_cache
def combined(k1,k2):
    raw=json.loads(Path(__file__).with_name('pvglue24.json').read_text())
    x,p,X,ms=sp.symbols('x p X M')
    expressions=[]
    for channel in range(4):
        for l in range(8):
            terms=[]
            for j in range(8):
                row=channel*64+j//2*16+l*2+j%2
                count=j.bit_count()
                terms.append(sp.sympify(raw[row])*k1**(3-count)*k2**count)
            expressions.append(sum(terms))
    return sp.lambdify((x,p,X,ms),expressions,'numpy',cse=True)

def odd(x,t,order=48,loop_order=24,k1=1.46,k2=.414,restricted=False):
    """Last index Sivers, linearity, longitudinal worm gear, pretzelosity."""
    x,t=np.broadcast_arrays(x,t)
    if np.any(t<=0):raise ValueError('finite positive t required for this representation')
    x=x[...,None];t=t[...,None]
    X,wt=masses(order,restricted)
    cutoff=.384 if restricted else .448
    if restricted:k1,k2=1.28,0.
    L=x*X**2+(1-x)*(cutoff**2-x*M*M)
    a,w=roots_legendre(loop_order);a=(a+1)/2;w=w/2*a*(1-a)/(8*np.pi)
    c=L[...,None]+t[...,None]*a*(1-a)
    s0=2*w/c**3;s2=w/(c*c*t[...,None]);s4=2*w/(c*t[...,None]**2)
    masters=[v.sum(axis=-1) for v in (s0,-a*s0,a*a*s0+s2/2,a*a*s0+s2,
         -a**3*s0-2*a*s2,a**4*s0+4*a*a*s2+s4,a**4*s0+3.5*a*a*s2+.5*s4,
         -a**3*s0-1.5*a*s2)]
    coef=combined(k1,k2)(x,np.sqrt(t),X,M)
    fact=.57583*(1-x)**4*wt/((2*np.pi)**3*(t+L)**2)
    return np.stack([(fact*sum(coef[8*j+i]*m for i,m in enumerate(masters))).sum(axis=-1)
                    for j in range(4)],axis=-1)
