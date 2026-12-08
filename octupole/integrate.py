"""Direct recoil-frame quadrature reused across HO widths and source diagnostics."""
import numpy as np
from scipy.special import roots_legendre
from phase2.convolution import ho
from nuclear_model.impulse import MA, MN, A
from nuclear_model.spin import spin_polynomial

WIDTHS = (.09,.11,.13)
def shells(xbar,k,order,rmax,model):
    nr,nu,nphi=order
    rs,rw=roots_legendre(nr)
    us,uw=roots_legendre(nu)
    phi=2*np.pi*np.arange(nphi)/nphi
    residual=MA-MN+model.separation
    cut=model.cutoff
    lo_y=max(xbar/A,(MA-np.hypot(residual,cut)-cut)/MA)
    hi_y=min(1.,(MA-np.hypot(residual,cut)+cut)/MA)
    for r,dr in zip((1+rs)*rmax/2,rw*rmax/2):
        mid=(MA-np.hypot(residual,r))/MA
        lo=max(-1.,(lo_y-mid)*MA/r)
        hi=min(1.,(hi_y-mid)*MA/r)
        if hi<=lo:
            continue
        u=(hi+lo)/2+(hi-lo)/2*us
        tr=np.sqrt(1-u*u)[:,None]
        v=np.stack(np.broadcast_arrays(tr*np.cos(phi),tr*np.sin(phi),u[:,None]),axis=-1).reshape(-1,3)
        y=np.repeat(mid+r/MA*u,nphi)
        xn=xbar/(A*y)
        z=k-xn*r*(v[:,0]+1j*v[:,1])
        weight=dr*r*r*(hi-lo)*np.pi/nphi*np.repeat(uw,nphi)/y
        yield r,xn,z,weight,v

def fold(x,k,b,order,rmax,model,widths=WIDTHS):
    out=np.zeros((len(widths),len(b.flavors),16,4))
    total=np.zeros((len(widths),len(b.flavors)))
    outside=np.zeros_like(total)
    for r,xn,z,w,v in shells(x,k,order,rmax,model):
        ops=b(xn,z,model,1)
        spin=np.einsum("ni,nj,ijbc->nbc",v,v,spin_polynomial(),optimize=True)
        active=np.einsum("n,nfjb,nbc->fcj",w,ops,spin,optimize=True)
        scalar=ops[:,:,:,0]
        neutron=scalar[:,b.swap]
        total_s=np.einsum("n,nfj->fj",2*w,scalar+neutron)
        active[:,0,:]+=np.einsum("n,nfj->fj",2*w,neutron)
        outside_w=w*((xn<.001)|(xn>.7))
        pden=abs(scalar[:,:,0])+2*abs(neutron[:,:,0])
        sden=2*(abs(scalar[:,:,0])+abs(neutron[:,:,0]))
        for j,width in enumerate(widths):
            hp,hs=ho(r,width,True),ho(r,width,False)
            out[j]+=hp*active
            out[j,:,0,:]+=hs*total_s
            total[j]+=hp*(w@pden)+hs*(w@sden)
            outside[j]+=hp*(outside_w@pden)+hs*(outside_w@sden)
    return out,np.divide(outside,total,out=np.zeros_like(total),where=total>0)
