"""Mechanism, orbital, spin and curvature sensitivity at the named benchmark."""
import argparse,csv,json
from dataclasses import replace
from pathlib import Path
import numpy as np
from scipy.special import roots_hermite
from nuclear_model.impulse import project,MN,A,calculate
from nuclear_model.inputs import JamGrid,SWAP,Q0
from nuclear_model.moments import sum_rules,momentum_above_one
from nuclear_model.spin import projector
from .production import MODEL,OUT
from .minimal import run
from .convolution import direct,weighted,ho
from .radial import woods_saxon


class MinimalOperators:
    def __init__(self,grid):
        self.grid=grid;self.flavors=grid.flavors;self.swap=SWAP
    def __call__(self,x,z,model,link):
        unique,i=np.unique(x,return_inverse=True)
        f,g=self.grid(unique)
        norm=np.exp(-abs(z)**2/model.beta)/(np.pi*model.beta)
        v=np.zeros((len(z),len(self.flavors),4,4))
        v[:,:,0,0]=f[i,0]*norm[:,None]
        v[:,:,1,3]=g[i,0]*norm[:,None]
        return v

def fermi():
    from numpy.polynomial import Polynomial
    f=Polynomial([0,1])*Polynomial([1,-1])**4
    H2=(Polynomial([0,0,1])*f).deriv(2)
    t,w=roots_hermite(96)
    rows=[];fits=[]
    for x in (.12,.30,.55,.85,.97):
        for a in (.01,.015,.02,.04,.06,.08,.11,.14):
            y=(1+a*t/MN)/A;xn=x/(A*y)
            mask=(xn>0)&(xn<1)
            g=np.dot(w[mask]*(2/3)*(1-2*t[mask]**2),f(xn[mask])/y[mask])/np.sqrt(np.pi)
            lead=-A*a*a/(3*MN**2)*H2(x)
            rows.append((x,a,g,lead,g-lead,(g-lead)/a**4))
        subset=rows[-8:-5];aa=np.array([r[1] for r in subset])
        c4,c2=np.polyfit(aa**2,[r[2]/r[1]**2 for r in subset],1)
        fits.append((x,c2,-A/(3*MN**2)*H2(x),c4))
    for name,header,values in [('fermi_expansion',['xbar','a_GeV','exact_collinear','leading','residual','residual_over_a4'],rows),
            ('fermi_asymptotic_fit',['xbar','fit_c2','analytic_c2','fit_c4'],fits)]:
        with (OUT/(name+'.csv')).open('w') as stream:
            w=csv.writer(stream,lineterminator='\n');w.writerow(header);w.writerows(values)

def studies(repo):
    fermi()
    b=JamGrid(repo);ens=JamGrid(repo,range(96));backend=MinimalOperators(b)
    ref=MODEL
    k=.45;x=.3
    phase1=np.load('results/nuclear_model/distributions/grid.npz')
    baseline={}
    for mode in ('frozen','smeared','recoil'):
        i=list(phase1['modes']).index(mode);j=list(phase1['scenarios']).index('plus')
        z=project(calculate(x,k,replace(ref,mode=mode),b,'plus',(64,10)))[0]
        y=phase1['weighted'][i,j,list(phase1['xbar']).index(x),list(phase1['k']).index(k)]
        baseline[mode]=dict(max_abs=float(abs(z-y).max()),ratios=(z[:,18]/z[:,0]).tolist())
        np.testing.assert_allclose(z,y,atol=1e-11,rtol=1e-11)
    (OUT/'baseline_cells.json').write_text(json.dumps(baseline,indent=1))
    with (OUT/'mechanisms.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(['Q_GeV','xbar','k_or_integrated','flavor','neither','longitudinal','transverse','both','interaction'])
        for kval in (k,None):
            values=[]
            for mode,tr in [('frozen',False),('recoil',False),('frozen',True),('recoil',True)]:
                z,_=run(x,kval,replace(ref,mode=mode,transverse_recoil=tr),b)
                values.append(project(z)[0,:,18])
            values.append(values[3]-values[1]-values[2]+values[0])
            for fl,v in zip(b.flavors,np.array(values).T):w.writerow([Q0,x,kval or 'integrated',fl,*v])
    xx=np.unique([.12,.2,.3,.45,.6,.85,*b.x[(b.x>.285)&(b.x<.32)]])
    with (OUT/'curvature.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(['Q_GeV','xbar','flavor','member','pchip_left','pchip_right','fd','local_poly'])
        for x0 in xx:
            log=np.log(x0);curve=ens.curves[1]
            direct2=lambda a:(curve(a,2)+curve(a,1))/np.exp(a)
            left,right=direct2(log-1e-10),direct2(log+1e-10)
            step=.005*x0;xx0=x0+step*np.arange(-4,5)
            yy=ens(xx0)[1]*xx0[:,None,None]**2
            fd=(yy[5]-2*yy[4]+yy[3])/step**2
            poly=2*np.polynomial.polynomial.polyfit(xx0-x0,yy.reshape(9,-1),3)[2].reshape(fd.shape)
            for i,fl in enumerate(ens.flavors):
                for m in range(96):w.writerow([Q0,x0,fl,m,left[m,i],right[m,i],fd[m,i],poly[m,i]])
    radial,meta=woods_saxon()
    variants=[('HO',ref,False,ho),('WS',ref,False,radial),('WS_rotated',ref,True,radial),
              ('HO_rotated',ref,True,ho),('rotated_frozen',replace(ref,mode='frozen'),True,ho),
              ('canonical_frozen',replace(ref,mode='frozen'),False,ho)]
    for a in (.09,.13):
        for key,changes in [('p',dict(ap=a)),('s',dict(ass=a)),('both',dict(ap=a,ass=a))]:
            variants.append((f'{key}_{a}',replace(ref,**changes),False,ho))
    for beta in (.15,.40):variants.append((f'beta_{beta}',replace(ref,beta=beta),False,ho))
    for e in (.008,.012):variants.append((f'sep_{e}',replace(ref,separation=e),False,ho))
    row=[]
    for name,m,rot,rad in variants:
        for xx1,kk in [(.12,.25),(.30,.45),(.60,.80)]:
            w=[weighted(direct(xx1,kk,m,backend,o,rmax=1.65,rotation=rot,radial=rad),b.flavors)
               for o in [(42,32,16),(58,48,24)]]
            row.append((name,xx1,kk,*w))
    np.savez_compressed(OUT/'sensitivity.npz',model=[v[0] for v in row],xbar=[v[1] for v in row],
                    k=[v[2] for v in row],weighted=[v[4] for v in row],
                    error=[abs(v[4]-v[3]) for v in row],Q_GeV=Q0,flavors=b.flavors,link='[+] or [+,+]')
    (OUT/'radial.json').write_text(json.dumps(meta,indent=1))
    m=sum_rules(b,ref);m['above_one_momentum']=momentum_above_one(b,ref)
    (OUT/'canonical_moments.json').write_text(json.dumps(m,indent=1))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repo',type=Path);studies(p.parse_args().repo)
