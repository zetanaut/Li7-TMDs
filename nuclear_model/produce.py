"""Generate first-review distributions, replica spreads and individual-input attribution."""
import argparse
import csv
from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
from importlib.metadata import version
import numpy as np
from . import ROOT
from .impulse import A,MA,Model,calculate,project,geometry
from .inputs import AnalyticFixture,JamGrid,Q0,TERMS,SWAP
from .spin import joint,projector

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def manifest(config,backend):
    return dict(config_sha256=digest(config),revision=subprocess.check_output(
        ['git','-C',ROOT,'rev-parse','HEAD'],text=True).strip(),
        code_sha256={p.name:digest(p) for p in sorted(Path(__file__).parent.glob('*.py'))},
        python=sys.version,platform=platform.platform(),
        dependencies={p:version(p) for p in ('numpy','sympy','scipy','matplotlib')},
        data_sha256={str(p.relative_to(backend.repository)):digest(p)
                     for p in getattr(backend,'files',[])})

def weighted_terms(parts):
    return np.stack([project(parts[:,:,i]) for i in range(len(TERMS))],axis=2)

def scenario_response(parts,sc):
    if sc=='minimal':
        return parts[:,:,:2].sum(axis=2)
    sign={'even':0,'plus':1,'minus':-1}[sc]
    out=parts.sum(axis=2)
    odd=parts[:,:,7].copy()
    odd[:,:6]+=parts[:,:6,6]
    odd[:,6]+=parts[:,6,[4,5,8]].sum(axis=1)
    return out+(sign-1)*odd

class Vary:
    def __init__(self,grid,sector):
        self.grid=grid
        self.sector=sector
        for key in ('name','flavors','x','members'):
            setattr(self,key,getattr(grid,key))
    def __call__(self,x):
        f,g=self.grid(x)
        if self.sector=='f':
            g=np.broadcast_to(g[:,:1],g.shape)
        else:
            f=np.broadcast_to(f[:,:1],f.shape)
        return f,g

def signed_fraction(x,k,m,b,order):
    """Share of absolute f00 carried by nodes violating f >= |Delta f|."""
    total=np.zeros(len(b.flavors));invalid=total.copy()
    if x>=1 and m.mode=='frozen':
        return invalid
    for a,p_count,n_count,shell in ((m.ap,1,2,'p'),(m.ass,2,2,'s')):
        xn,mom=geometry(x,k,a,m,order,b.x)
        if not len(xn):continue
        f,g=b(xn);f=f[:,0];g=g[:,0]
        weight=mom[0][0 if shell=='s' else 1].real
        source=weight@abs(f)
        bad=weight@(abs(f)*(f<abs(g)))
        total+=p_count*source+n_count*source[SWAP]
        invalid+=p_count*bad+n_count*bad[SWAP]
    return np.divide(invalid,total,out=np.zeros_like(total),where=total>0)

def production(config,out,repo):
    cfg=json.loads(config.read_text())
    central=JamGrid(repo)
    first,last=cfg['replicas']
    grid=JamGrid(repo,[0,*range(first,last+1)])
    model=Model(**cfg['reference'])
    out.mkdir(parents=True,exist_ok=False)
    meta=manifest(config,grid)
    meta['config']=cfg
    orders=cfg['orders']
    nmode,nsc=len(cfg['modes']),len(cfg['scenarios'])
    xs,ks=cfg['xbar'],cfg['k_GeV']
    nf=len(central.flavors)
    shape=(nmode,nsc,len(xs),len(ks),nf,32)
    vals=np.empty(shape); errs=np.empty(shape); eig=np.empty(shape[:-1])
    signed=np.empty((nmode,len(xs),len(ks),nf))
    fit=np.empty((2,len(ks),nf,32)); widths=[]; attribution=[]
    labels=[projector('gluon' if f==6 else 'quark')[0] for f in range(nf)]
    for mi,mode in enumerate(cfg['modes']):
        for xi,x in enumerate(xs):
            for ki,k in enumerate(ks):
                m=replace(model,mode=mode)
                signed[mi,xi,ki]=signed_fraction(x,k,m,central,orders[-1])
                parts=[calculate(x,k,m,central,'plus',o,by_input=True) for o in orders]
                ext=calculate(x,k,replace(m,cutoff=cfg['extended_cutoff']),central,'plus',orders[-1],by_input=True)
                for si,sc in enumerate(cfg['scenarios']):
                    results=[scenario_response(p,sc) for p in [*parts,ext]]
                    a,b,c,d=[project(r)[0] for r in results]
                    idx=(mi,si,xi,ki)
                    vals[idx]=c
                    # Conservative observed differences and an absolute roundoff allowance.
                    errs[idx]=np.maximum.reduce([abs(c-b),abs(c-a),abs(c-d)])+64*np.finfo(float).eps*np.max(abs(results[2][0]),axis=(1,2))[:,None]
                    for f in range(nf):
                        eig[idx+(f,)]=np.linalg.eigvalsh(joint(results[2][0,f],'gluon' if f==6 else 'quark'))[0]
                if mode=='recoil' and x==.3:
                    for j,sector in enumerate(('f','g')):
                        ensemble=project(calculate(x,k,m,Vary(grid,sector),'plus',orders[-1]))
                        fit[j,ki]=ensemble[1:].std(axis=0,ddof=1)
                    for a in cfg['width_scenarios']:
                        for beta in cfg['beta_scenarios']:
                            v=project(calculate(x,k,replace(m,ap=a,ass=a,beta=beta),central,'plus',orders[-1]))[0]
                            widths.append(v)
                if x in (.3,.72) and k in (.35,.8):
                    tv=weighted_terms(parts[-1])[0]
                    for f,fl in enumerate(central.flavors):
                        for i,label in enumerate(labels[f]):
                            attribution.append([mode,x,k,fl,label.id(),*tv[f,:,i]])
            print(mode,x,flush=True)
    np.savez_compressed(out/'grid.npz',weighted=vals,error=errs,min_eigenvalue=eig,
        signed_fraction=signed,pdf_std=fit[0],helicity_std=fit[1],sensitivity=np.array(widths).reshape(len(ks),-1,nf,32),
        xbar=xs,k=ks,flavors=central.flavors,modes=cfg['modes'],scenarios=cfg['scenarios'],
        labels=[[l.id() for l in group] for group in labels])
    with (out/'input_responses.csv').open('w') as stream:
        writer=csv.writer(stream);writer.writerow(['mode','xbar','k_GeV','flavor','label',*TERMS]);writer.writerows(attribution)
    with gzip.open(out/'distributions.csv.gz','wt') as stream:
        writer=csv.writer(stream)
        writer.writerow(['config','Q0_GeV','mode','scenario','link','color','x_A','xbar','k_GeV','flavor','K','m','channel','n','weighted_GeV-2','absolute_numerator','f00_GeV-2','ratio','raw_GeV-2','integration_error','signed_input_fraction','status'])
        for mi,si,xi,ki,f in np.ndindex(shape[:-1]):
            idx=mi,si,xi,ki,f
            x,k=xs[xi],ks[ki];sc=cfg['scenarios'][si];fl=central.flavors[f]
            f0=vals[idx][0];e0=errs[idx][0]
            link='[-]' if sc=='minus' else '[+]'
            if fl=='g':
                link='[-,-]' if sc=='minus' else '[+,+]'
            constants=projector('gluon' if fl=='g' else 'quark')[1]
            for i,label in enumerate(labels[f]):
                val,error=vals[idx][i],errs[idx][i]
                flags=[]
                bad=signed[mi,xi,ki,f]
                usable=f0>8*e0 and eig[idx]>=-8*e0 and bad<=.01
                if bad>.01:flags.append('signed_nucleon_input')
                if f0==0 and cfg['modes'][mi]=='frozen' and x>=1:flags.append('outside_support')
                elif not usable:flags.append('signed_or_unresolved_denominator')
                if val==0 and error==0:flags.append('zero')
                elif abs(val)<=8*error:flags.append('below_resolution')
                elif error>.005*abs(val):flags.append('quadrature_limited')
                writer.writerow([meta['config_sha256'][:12],Q0,cfg['modes'][mi],sc,link,
                    'same-direction' if fl=='g' else 'fundamental',x/A,x,k,fl,label.K,label.m,label.channel,label.n,
                    val,abs(val),f0,val/f0 if usable else '',val/(constants[i]*(k/MA)**label.n) if k else '',error,bad,'|'.join(flags) or 'resolved'])
    meta['artifacts']={p.name:digest(p) for p in sorted(out.iterdir())}
    (out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=Path(__file__).with_name('config.json'))
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--jam-repo',type=Path,required=True)
    args=parser.parse_args()
    production(args.config,args.output,args.jam_repo)
