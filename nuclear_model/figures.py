"""Distribution figures and channel tables from serialized distributions."""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np
from .inputs import TERMS

def draw(folder,out):
    cfg=json.loads((folder/'manifest.json').read_text())['config']
    data=np.load(folder/'grid.npz')
    out.mkdir(parents=True,exist_ok=True)
    v=data['weighted'][0,2];error=data['error'][0,2]
    eig=data['min_eigenvalue'][0,2];k=data['k'];x=data['xbar']
    ix=cfg['xbar'].index(.3);sel=x<=.85
    def values(f,i):
        return np.ma.masked_where((eig[:,:,f]<-8*error[:,:,f,0])|(data['signed_fraction'][0,:,:,f]>.01)|
            (abs(v[:,:,f,i])<=8*error[:,:,f,i])|(error[:,:,f,i]>.005*abs(v[:,:,f,i])),v[:,:,f,i])
    def save(fig,name):
        fig.savefig(out/(name+'.png'),dpi=165,bbox_inches='tight')
        plt.close(fig)
    plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for f,color in ((0,'#245496'),(1,'#bb5131'),(6,'#387850')):
        fl=str(data['flavors'][f])
        ax[0,0].semilogy(k,values(f,0)[ix],label=fl,color=color)
        ax[0,1].plot(x,values(f,18)[:,5],'.-',label=fl,color=color)
        ax[1,0].plot(k,values(f,18)[ix]/values(f,0)[ix],color=color,label=fl)
        ax[1,1].semilogy(k,abs(values(f,18)[ix]),color=color,label=fl)
    for a,title in zip(ax.flat,['Unpolarized denominator · x̄ = 0.30','Longitudinal octupole · k = 0.45 GeV',
            'Weighted g30 / f00 · x̄ = 0.30','Absolute longitudinal numerator · x̄ = 0.30']):
        a.set_title(title);a.legend();a.set_xlabel('k (GeV)');a.set_ylabel('GeV⁻²')
    ax[0,1].set_xlabel('x̄ = 7 x_A');ax[1,0].set_ylabel('ratio')
    save(fig,'distributions')
    fig,ax=plt.subplots(7,4,figsize=(14,15),layout='constrained',sharex=True)
    for half,f in enumerate((0,6)):
        for off in range(14):
            i=18+off;a=ax[off//2,2*half+off%2]
            for mode,color in ((0,'#245496'),(1,'#ad6838')):
                y=data['weighted'][mode,2,ix,:,f,i];e=data['error'][mode,2,ix,:,f,i]
                mask=(abs(y)<=8*e)|(e>.005*abs(y))|(data['min_eigenvalue'][mode,2,ix,:,f]<0)|(data['signed_fraction'][mode,ix,:,f]>.01)
                a.plot(k,np.ma.masked_where(mask,y),'.-',color=color,ms=3,label=str(data['modes'][mode]))
            a.axhline(0,color='0.8',lw=.6)
            a.set_title(str(data['flavors'][f])+' '+str(data['labels'][f,i]).split('.')[-2]+str(data['labels'][f,i]).split('.')[-1])
            a.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
    ax[0,0].legend(fontsize=8);fig.supxlabel('k (GeV)');fig.supylabel('Weighted coefficient (GeV⁻²)')
    fig.suptitle('Fourteen octupole amplitudes per sector · x̄ = 0.30 · plus-link scenario')
    save(fig,'octupole')
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for a,(f,i) in zip(ax.flat,[(0,18),(6,18),(0,22),(6,31)]):
        z=values(f,i)[sel];scale=float(np.ma.max(abs(z)))
        pic=a.pcolormesh(k,x[sel],z,cmap='RdBu_r',norm=SymLogNorm(scale/100,vmin=-scale,vmax=scale),shading='nearest')
        if z.min()<0<z.max():a.contour(k,x[sel],z,levels=[0],colors='black',linewidths=.9)
        fig.colorbar(pic,ax=a);a.set_title(str(data['flavors'][f])+' '+str(data['labels'][f,i]))
        a.set_xlabel('k (GeV)');a.set_ylabel('x̄')
    fig.suptitle('Signed weighted amplitudes (GeV⁻²) · blank cells fail the display criteria')
    save(fig,'signs')
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for col,f in enumerate((0,6)):
        i=18;central=values(f,i)[ix]
        var=data['sensitivity'][:,:,f,i]
        ax[0,col].fill_between(k,var.min(axis=1),var.max(axis=1),color='#dadada',label='oscillator / intrinsic widths')
        for name,color in [('helicity_std','#457ab4'),('pdf_std','#c38236')]:
            s=data[name][:,f,i]
            ax[0,col].fill_between(k,central-s,central+s,color=color,alpha=.45,label=name.replace('_std',' replicas'))
        ax[0,col].plot(k,central,color='black');ax[0,col].legend(fontsize=8)
        ax[0,col].set_title(str(data['flavors'][f])+' g30 (GeV⁻²)')
        for ident in ('g.10[0]','f.20[0]','g.30[0]'):
            i=next(j for j,l in enumerate(data['labels'][f]) if l.endswith(ident))
            ax[1,col].plot(k,values(f,i)[ix]/values(f,0)[ix],label=ident)
        ax[1,col].set_yscale('symlog',linthresh=1e-5);ax[1,col].legend();ax[1,col].set_ylabel('weighted / f00')
    fig.supxlabel('k (GeV)');fig.suptitle('Parameter sensitivity and target-rank dependence · x̄ = 0.30')
    save(fig,'sensitivity')
    with (folder/'input_responses.csv').open() as stream:
        rows=list(csv.DictReader(stream))
    with (out/'channels.csv').open('w') as stream:
        writer=csv.writer(stream);writer.writerow(['flavor','label','resolved_recoil_inputs','resolved_frozen_inputs','minimal','even','plus','minus'])
        for f,fl in enumerate(data['flavors']):
            for i in range(18,32):
                label=data['labels'][f,i]
                def contributors(mode):
                    subset=[r for r in rows if r['mode']==mode and r['flavor']==fl and r['label']==label]
                    return ' '.join(t for t in TERMS if max(abs(float(r[t])) for r in subset)>1e-12)
                flags=[]
                for si in range(4):
                    w=data['weighted'][0,si,:,:,f,i];e=data['error'][0,si,:,:,f,i]
                    resolved=(abs(w)>8*e)&(e<.005*abs(w))&(eig[:,:,f]>=0)&(data['signed_fraction'][0,:,:,f]<=.01)
                    flags.append('resolved' if resolved.any() else 'no resolved amplitude')
                writer.writerow([fl,label,contributors('recoil'),contributors('frozen'),*flags])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path('results/nuclear_model/distributions'))
    p.add_argument('--output',type=Path,default=Path('results/nuclear_model/figures'))
    args=p.parse_args();draw(args.input,args.output)
