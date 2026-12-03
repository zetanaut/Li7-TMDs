"""Publication review panels. Plot only grid cells used in the tabulated estimates."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from .tables import OUT,read,BCR,BCRT,RT,TAB,EQ,SIV,PV,JAM

BLUE='#155d87'
RED='#ac4525'
GREEN='#227450'
PURPLE='#7d548e'
xs=[.05,.12,.20,.30,.45,.60]
ks=[.02,.16,.25,.45,.65,.80,1.]
pretty=lambda s:s.split('.',1)[1]
def page(title,subtitle):
    fig,axes=plt.subplots(4,4,figsize=(12,9))
    fig.subplots_adjust(left=.07,right=.97,top=.86,bottom=.085,hspace=.91,wspace=.43)
    fig.text(.07,.952,title,fontsize=19,weight='bold')
    fig.text(.07,.908,subtitle,fontsize=10)
    return fig,axes.ravel()

def tree_atlas(rows):
    cmap=plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#d2d5d6')
    with PdfPages(OUT/'tree_atlas.pdf') as pdf:
        for fl in ('u','d','g'):
            tag=RT if fl=='g' else BCRT
            part=[r for r in rows if r['model']==tag and r['flavor']==fl and '+' in r['plot_link']]
            labels=list(dict.fromkeys(r['label'] for r in part))
            fig,axes=page(f'Tree octupoles   /   {fl if fl=="g" else fl+" valence"}',
                ('Restricted WW gluon   ·   Q = 1.64 GeV   ·   [+,+]' if fl=='g' else
                 'BCR valence quark   ·   Q = 0.548 GeV   ·   [+]')+'     |     Weighted harmonic / f₀₀')
            for ax,lab in zip(axes,[None,*labels]):
                sample=[r for r in part if r['label']==(lab or labels[0])]
                arr=np.full((6,7),np.nan)
                states={r['final_status'] for r in sample}
                for r in sample:
                    i,j=xs.index(float(r['xbar'])),ks.index(float(r['k_GeV']))
                    v=r['accepted_model_ratio']
                    if lab and v:arr[i,j]=float(v)
                    if lab is None:arr[i,j]=float(r['f00'])
                scale=np.nanmax(abs(arr)) if np.isfinite(arr).any() else 0
                ax.imshow(arr,origin='lower',aspect='auto',cmap=cmap if lab else 'Blues',vmin=-(scale or 1) if lab else 0,vmax=scale or 1)
                if scale==0:
                    note=('selection zero' if 'structural_zero' in states else 'zero input' if 'zero_input_tree' in states else 'below resolution')
                    ax.text(.5,.5,note,ha='center',va='center',transform=ax.transAxes,fontsize=10,
                            bbox=dict(facecolor='white',alpha=.8,edgecolor='none'))
                title=pretty(lab) if lab else 'f₀₀  (GeV⁻²)'
                ax.set_title(title+(('   ±' if lab else '   max ')+f'{scale:.2g}' if scale else ''),fontsize=10)
                ax.set_xticks([0,3,6],['.02','.45','1'])
                ax.set_yticks([0,3,5],['.05','.30','.60'])
            axes[-1].axis('off')
            axes[-1].text(0,.5,'Blue < 0 < red\nScale printed per panel\nGray = masked / unresolved\nWhite = zero',fontsize=9,va='center')
            fig.supxlabel('k (GeV)    ·    f₀₀ > 8e₀ and ≥1% of slice maximum    ·    accepted spectral and applicable fit screens',fontsize=10)
            fig.supylabel('x̄   ·   rows are the six sampled fractions',fontsize=10)
            pdf.savefig(fig)
            fig.savefig(OUT/f'tree_{fl}.png',dpi=115)
            plt.close(fig)

def signed_atlas(rows):
    with PdfPages(OUT/'signed_atlas.pdf') as pdf:
        for fl in ('u','d','g'):
            part=[r for r in rows if r['flavor']==fl and r['xbar']=='0.3' and r['model'] in (BCR,SIV,TAB,EQ)]
            labs=list(dict.fromkeys(r['label'] for r in part))
            for ratio in (False,True):
                fig,axes=page(f'Signed one-loop estimates   /   {fl if fl=="g" else fl+" valence"}',
                    ('Restricted WW · 1.64 GeV' if fl=='g' else 'BCR · 0.548 GeV')+'    |    x̄ = 0.30    |    '+
                    ('Signed response / matched tree f₀₀' if ratio else 'Weighted amplitudes (GeV⁻²)'))
                for ax,lab in zip(axes,[None,*labs]):
                    sub=[r for r in part if r['label']==(lab or labs[0])]
                    if fl=='g':
                        tags=([TAB,EQ] if lab and '.h.' in lab else [SIV] if lab and '.f.' in lab else [TAB])
                    else:tags=[BCR]
                    ax.set_title(pretty(lab) if lab else 'Tree f₀₀  (GeV⁻²)',fontsize=10)
                    ax.axhline(0,lw=.6,color='.75')
                    for r in sub:
                        if r['model'] not in tags:continue
                        future='+' in r['plot_link']
                        status=r['final_status']
                        value=r['signed_ratio_to_tree'] if ratio else r['link_amplitude']
                        if lab is None:
                            if not future:continue
                            value=r['tree_f00']
                        elif value=='' or status not in ('resolved','structural_zero'):continue
                        color=PURPLE if r['model']==EQ else BLUE
                        ax.plot(float(r['k_GeV']),float(value),marker='o' if future else '+',ms=5,
                            mfc='none' if r['source_spectral_screen']=='fail' else color,mec=color,ls='')
                    if lab and all(r['final_status']=='structural_zero' for r in sub):
                        ax.text(.5,.67,'selection zero',fontsize=8,ha='center',transform=ax.transAxes)
                    ax.tick_params(labelsize=8)
                    ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
                    ax.set_xlim(-.03,1.05)
                axes[-1].axis('off')
                note=('Table 7 · Eq. 42 (purple)\nSivers f identical for both\n' if fl=='g' else '')
                axes[-1].text(0,.95,note+'○ future, + past\nOpen circle = source fails\nGaps = masked / unresolved',va='top',fontsize=9)
                fig.supxlabel('k (GeV)    ·    Constituent positivity fails at the benchmark. Both links shown.',fontsize=10)
                pdf.savefig(fig)
                if fl=='g' and ratio:
                    fig.savefig(OUT/'signed_gluon_ratio.png',dpi=120)
                plt.close(fig)

def helicity(rows):
    comparisons=read(OUT/'helicity_benchmark.csv')
    with PdfPages(OUT/'helicity.pdf') as pdf:
        fig,axes=plt.subplots(3,5,figsize=(13,8),layout='constrained')
        fig.suptitle('Helicity octupoles at x̄ = 0.30   /   accepted model ratios',fontsize=17)
        for i,fl in enumerate(('u_v','d_v','g')):
            for m in range(-1,4):
                ax=axes[i,m+1]
                ax.set_title(f'{fl}  ·  '+('f₀₀  (GeV⁻²)' if m<0 else f'g₃{m}[{m}] / f₀₀'),fontsize=10)
                tags=[(JAM,BLUE,'o'),(RT if fl=='g' else BCRT,RED,'s')]
                if fl=='g':tags.append((PV,GREEN,'^'))
                for tag,color,marker in tags:
                    f=fl if tag==JAM else fl[0]
                    for r in rows:
                        if r['model']!=tag or r['flavor']!=f or r['xbar']!='0.3' or '+' not in r['plot_link']:continue
                        if '.g.3'+str(max(m,0))+'[' not in r['label']:continue
                        val=r['accepted_model_ratio']
                        if m<0:val=r['f00']
                        if val!='':ax.plot(float(r['k_GeV']),float(val),marker,color=color,ms=4)
                if m in (-1,0):
                    r=next(a for a in comparisons if a['flavor']==fl and a['model']!=JAM)
                    ax.plot(.45,float(r['ratio' if m==0 else 'f00']),'D',color=PURPLE,ms=5)
                ax.axhline(0,lw=.5,color='.75')
                ax.tick_params(labelsize=8)
                ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
        fig.supxlabel('k (GeV)    ·    ● JAM 2.49622 GeV     ■ native tree (0.548 quark / 1.64 gluon)     ▲ PVGlue20 1.64     ◆ BDSSV24/NNPDF 2.49622',fontsize=10)
        pdf.savefig(fig)
        plt.close(fig)
        fig,axes=plt.subplots(3,3,figsize=(11.8,8),layout='constrained')
        fig.suptitle('Helicity sensitivity   /   x̄ = 0.30,  k = 0.45 GeV,  Q = 2.49622 GeV',fontsize=15)
        data=read(OUT/'sensitivity.csv')
        for i,fl in enumerate(('u','d','g')):
            for j,(study,labels) in enumerate([('motion',['Frozen','Long.','Trans.','Both','Mixed']),
                                                 ('nuclear',['HO','WS','a=.09','a=.13','β=.15','β=.40'])]):
                selected=[r for r in data if r['study']==study and r['flavor']==fl]
                axes[i,j].bar(range(len(selected)),[float(r['value']) for r in selected],color=BLUE if j==0 else GREEN)
                axes[i,j].set_xticks(range(len(labels)),labels,fontsize=8)
                axes[i,j].set_title(fl+'   ·   '+('Motion, weighted g₃₀ (GeV⁻²)' if j==0 else 'Radial and Gaussian width, g₃₀/f₀₀'),fontsize=10)
            ax=axes[i,2]
            for j,r in enumerate(a for a in comparisons if a['flavor']==fl):
                ax.plot([j,j],[float(r['replica_q16']),float(r['replica_q84'])],lw=3,color=BLUE)
                ax.plot(j,float(r['ratio']),'o',color=RED)
            ax.set_xticks([0,1],['JAM','BDSSV24/NNPDF'],fontsize=8)
            ax.set_xlim(-.5,1.5)
            ax.set_title(fl+'   ·   Central and replica 16–84%, g₃₀/f₀₀',fontsize=10)
            for ax in axes[i]:ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
        pdf.savefig(fig)
        fig.savefig(OUT/'helicity_sensitivity.png',dpi=120)
        plt.close(fig)

def main():
    rows=read(OUT/'octupoles.csv')
    tree_atlas(rows)
    signed_atlas(rows)
    helicity(rows)

if __name__=='__main__':
    main()
