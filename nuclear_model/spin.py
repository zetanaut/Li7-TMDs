"""Source-ordered spin operators, CG densities and Appendix A projectors."""
from functools import lru_cache
import numpy as np
from correlator_foundations import coordinates, map_matrix, target_component_operators

SIGMA = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])

@lru_cache
def operators():
    ops = target_component_operators()
    return np.array([ops[key].tolist() for key in coordinates()], complex)

def cg(p):
    """sqrt(4pi) |p| times the Condon–Shortley angular map."""
    x, y, z = p
    plus = -np.sqrt(1.5)*(x+1j*y)
    minus = np.sqrt(1.5)*(x-1j*y)
    return np.array([[plus, np.sqrt(2)*z, minus/np.sqrt(3), 0],
                     [0, plus/np.sqrt(3), np.sqrt(2)*z, minus]])

def density(p, rho, a):
    v = cg(p)
    return (v @ rho @ v.conj().T * 2/(3*a*a) *
            np.exp(-np.dot(p,p)/a**2)/(np.pi**1.5*a**3))

@lru_cache
def spin_polynomial():
    """Coefficients of p_i p_j for n,Px,Py,Pz in the 16 target coordinates."""
    ops = operators()
    gram = np.einsum('aij,bji->ab',ops,ops).real
    dual = np.einsum('ab,bij->aij',np.linalg.inv(gram),ops)
    v = np.array([cg(p) for p in np.eye(3)])
    matrix = np.einsum('isu,bst,jtv,cvu->ijbc',v.conj(),SIGMA,v,dual)
    return ((matrix+matrix.swapaxes(0,1))/2).real

@lru_cache
def projector(species):
    labels, cart = map_matrix(species,kx=1,ky=0,mass=1)
    design = np.array(cart.tolist(),float)
    # Each column's nonzero magnitude is its STF constant at k/M=1.
    constants = np.max(abs(design),axis=0)
    normalized = design/constants
    return labels, constants, np.linalg.pinv(normalized), normalized

def joint(response,species):
    """Response shape (..., 16, 4) in F,G,ReH,ImH order."""
    blocks=np.einsum('...cb,cij->...bij',response,operators())
    basis=SIGMA[[0,3,1,2]].copy() if species=='quark' else SIGMA[[0,2,3,1]].copy()
    basis[3 if species=='quark' else 1] *= -1
    return np.einsum('buv,...bij->...uivj',basis,blocks).reshape(*response.shape[:-2],8,8)/2
