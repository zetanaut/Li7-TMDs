"""Human-readable tables and signed response figures, using only saved observables."""
import csv,gzip
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from nuclear_model.impulse import MA
from nuclear_model.spin import projector
from .production import OUT

def reversal(l):
    even_rank=l.K%2==0
    if l.channel=='f':return 1 if even_rank else -1
    if l.channel=='g' or l.species=='quark':return -1 if even_rank else 1
    return 1 if even_rank else -1

def weights(xs):
    x=np.array(sorted(xs));bounds=np.r_[x[0],(x[1:]+x[:-1])/2,x[-1]]
    return dict(zip(x,np.diff(bounds)))

def table():
    paths=sorted((OUT/'jam').glob('*.npz'))+sorted((OUT/'native').glob('*.npz'))
    rows=[];samples=defaultdict(list);pdfrows=[]
    for path in paths:
        with np.load(path) as z:
            tag=str(z['model']);fls=z['flavors'];x=float(z['xbar']);q=float(z['Q_GeV'])
            for j,k in enumerate(z['k']):
                for i,fl in enumerate(fls):
                    sp='gluon' if fl=='g' else 'quark';labs,c,_,_=projector(sp)
                    w=z['weighted'][j,i];err=z['error'][j,i];f=w[0];ok=z['denom_valid'][j,i]
                    frac=z['signed_fraction'][j,i]
                    ext=z['outside_fit_fraction'][j,i] if 'outside_fit_fraction' in z.files and tag=='PVGlue20' else ''
                    for h,l in enumerate(labs):
                        v=w[h];e=err[h];sign=reversal(l)
                        missing=tag=='PVGlue20' and sign<0
                        omitted=(tag=='minimal_JAM22' and (l.channel=='h' or sign<0)) or (tag=='BCR08_tree' and sign<0)
                        state=('unavailable_source_reproduction' if missing else 'omitted_constituent_input' if omitted else
                               'below_resolution' if abs(v)<=8*e else 'quadrature_limited' if e>.005*abs(v) else 'resolved')
                        visible=state=='resolved' and ok
                        ratio=v/f if visible else ''
                        rows.append([tag,q,'[+,+]' if fl=='g' else '[+]',x/7,x,k,fl,l.id(),l.K,l.m,l.n,sign,
                                     '' if missing else v,'' if missing else v/(c[h]*(k/MA)**l.n),f,ratio,
                                     '' if missing else e,'' if missing or f==0 else e/abs(f),frac,ext,
                                     z['min_eigenvalue'][j,i],z['matrix_error'][j,i],int(ok),state])
                        if .05<=x<=.6 and .02<=k<=1:
                            samples[tag,fl,l.id()].append((x,k,v,f,visible))
                    if tag=='minimal_JAM22':
                        g=z['replica_g30'][j,:,i];den=z['replica_f00'][j,:,i]
                        valid=z['replica_denom_valid'][j,:,i]
                        # Joint fit correlations between PDF and PPDF releases are undocumented.
                        pool=g[valid];d=den[valid]
                        if len(d) and ok:
                            ratios=(pool[:,None]/d[None,:]).ravel()
                            qs=np.quantile(ratios,[.16,.5,.84]).tolist()
                            fixed=np.quantile(pool/f,[.16,.5,.84]).tolist()
                            positive=np.mean(pool>0)
                        else:qs=fixed=['']*3;positive=''
                        pdfrows.append([q,x,k,fl,w[18],err[18],f,w[18]/f if ok else '',valid.mean(),positive,*qs,*fixed])
    header=['model','Q_GeV','link','x_A','xbar','k_GeV','flavor','label','K','m','n','reversal_sign','weighted','raw_C',
            'f00','display_ratio','error','error_over_abs_f00','source_negative_fraction','outside_fit_fraction',
            'joint_min_eigenvalue','matrix_error','denominator_valid','status']
    with gzip.open(OUT/'coefficients.csv.gz','wt') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(header);w.writerows(rows)
    with (OUT/'representative.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(header);w.writerows(r for r in rows if r[4]==.3 and r[5]==.45)
    with (OUT/'pdf_intervals.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(['Q_GeV','xbar','k','flavor','g30','e','f00','ratio','valid_fraction','positive_fraction',
            'indep_q16','indep_q50','indep_q84','fixed_q16','fixed_q50','fixed_q84']);w.writerows(pdfrows)
    with (OUT/'domain_statistics.csv').open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n');writer.writerow(['model','flavor','label','resolved_cells','total_cells','density_weighted_RMS',
                                                  'signed_ratio_at_max_abs','xbar_at_max','k_at_max'])
        for key,cells in samples.items():
            dx=weights(set(c[0] for c in cells));dk=weights(set(c[1] for c in cells))
            good=[c for c in cells if c[-1]]
            stats=['']*4
            if good:
                x,k,v,f,_=np.array(good).T
                measure=np.array([dx[a]*dk[b]*b for a,b in zip(x,k)])*f
                ratio=v/f;j=np.argmax(abs(ratio))
                stats=[np.sqrt(np.average(ratio**2,weights=measure)),ratio[j],x[j],k[j]]
            writer.writerow([*key,len(good),len(cells),*stats])
    with (OUT/'node_brackets.csv').open('w') as stream:
        wr=csv.writer(stream,lineterminator='\n');wr.writerow(['model','flavor','label','k','xbar_low','xbar_high'])
        for key,cells in samples.items():
            for k in sorted(set(c[1] for c in cells)):
                line=sorted(c for c in cells if c[1]==k)
                for a,b in zip(line,line[1:]):
                    if a[-1] and b[-1] and a[2]*b[2]<0:wr.writerow([*key,k,a[0],b[0]])
    return rows

def figures(rows):
    folder=OUT/'figures';folder.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False})
    for fl in ['u','d','ubar','dbar','s','sbar','g']:
        options=[('minimal_JAM22','JAM, Q = 2.50 GeV','#17688b')]
        if fl in ('u','d'):options.append(('BCR08_tree','BCR tree, Q ≈ 0.55 GeV','#a6452c'))
        if fl=='g':options.append(('PVGlue20','PVGlue20, Q = 1.64 GeV','#a6452c'))
        fig,axes=plt.subplots(4,4,figsize=(11,8),layout='constrained')
        labs=projector('gluon' if fl=='g' else 'quark')[0]
        for ax,h in zip(axes.flat,[0,2,*range(18,32)]):
            l=labs[h]
            ax.set_title(l.id().split('.',1)[1],fontsize=9)
            for tag,title,color in options:
                rr=sorted((r for r in rows if r[0]==tag and r[4]==.3 and r[6]==fl and r[7]==l.id() and r[5]<=1),key=lambda r:r[5])
                xx=[r[5] for r in rr];vv=[r[12] if r[-1]=='resolved' and r[-2] else np.nan for r in rr]
                ax.plot(xx,vv,'o',ms=2.8,color=color,label=title)
            if not any(np.isfinite(line.get_ydata()).any() for line in ax.lines):
                ax.set_yticks([]);ax.set_xlim(0,1.02)
                ax.text(.5,.57,'No displayed value',ha='center',va='center',transform=ax.transAxes,color='0.4')
            ax.axhline(0,color='0.65',lw=.5);ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
        axes.flat[0].legend(frameon=False,fontsize=7)
        fig.suptitle(f'{fl} in lithium-7   |   weighted densities per unit multipole at x̄ = 0.30')
        fig.supxlabel('Transverse momentum k (GeV)');fig.supylabel('Weighted amplitude (GeV⁻²)')
        for ext in ('png','pdf'):fig.savefig(folder/f'{fl}.{ext}',dpi=145)
        plt.close(fig)
if __name__=='__main__':figures(table())
