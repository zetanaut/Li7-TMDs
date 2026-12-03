"""Measured grid points at xbar=.30. No interpolation of holes or tiny amplitudes."""
import csv
from .tables import read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from nuclear_model.spin import projector
from .checks import OUT

def main():
    with (OUT/'coefficients.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if float(r['xbar'])==.3 and '-' not in r['link']]
    rows=[r for r in rows if not (r['model']=='A-minimal_JAM22-v1' and r['flavor'] in ('u','d'))]
    rows.extend(dict(r,flavor=r['flavor'][0]) for r in read(OUT/'jam_valence.csv') if r['xbar']=='0.3')
    names={'A-minimal_JAM22-v1':('JAM minimal · 2.50 GeV','#126284'),
           'A-BCR08_tree-v1':('BCR tree · 0.55 GeV','#a74d28'),
           'A-BCR08-v1':('BCR one loop · 0.55 GeV','#994039'),
           'A-PVGlue20-v1':('PVGlue20 · 1.64 GeV','#955624'),
           'R1-tree-v1':('Restricted tree · 1.64 GeV','#337750'),
           'R1-Sivers-v1':('Restricted Sivers only','#3b69a3'),
           'R1-Eq42-v1':('Restricted Eq. 42','#8c5a8f'),
           'R1-Table7-v1':('Restricted Table 7','#b36024')}
    with PdfPages(OUT/'octupoles.pdf') as pdf:
        for fl in ['u','d','g']:
            sp='gluon' if fl=='g' else 'quark'
            labs=[l for l in projector(sp)[0] if l.K==3]
            f0=projector(sp)[0][0]
            primary=['A-minimal_JAM22-v1']+(['A-PVGlue20-v1','R1-tree-v1'] if fl=='g' else ['A-BCR08_tree-v1'])
            comparison=['R1-Sivers-v1','R1-Eq42-v1','R1-Table7-v1'] if fl=='g' else ['A-BCR08-v1']
            common={}
            for r in rows:
                if r['flavor']==fl and r['label']==f0.id() and r['model'] in primary:
                    k=float(r['k_GeV']);common[k]=common.get(k,True) and r['denominator_valid']=='1'
            for page,tags in [('Canonical amplitudes',primary),('Ratio to number density',primary),('Perturbative amplitudes',comparison)]:
                ratio=page.startswith('Ratio')
                fig,axes=plt.subplots(4,4,figsize=(11,8.5))
                fig.subplots_adjust(left=.079,right=.98,top=.88,bottom=.085,wspace=.43,hspace=.65)
                fig.suptitle(f"Lithium-7   ·   {fl if fl=='g' else fl+' valence'}   ·   {page}",fontsize=17,y=.975)
                fig.text(.5,.925,'Canonical oscillator     |     x̄ = 0.30     |     future-pointing staple',ha='center',fontsize=10)
                for ax,l in zip(axes.flat,[f0,*labs]):
                    statuses=[];count=0
                    for tag in tags:
                        sub=[r for r in rows if r['flavor']==fl and r['label']==l.id() and r['model']==tag]
                        for r in sub:
                            k=float(r['k_GeV']);status=r['status']
                            if k>1:continue
                            if ratio and not common[k]:statuses.append('mask');continue
                            if status in ('structural_zero','zero_input_tree','omitted_constituent_input'):
                                statuses.append('model zero' if status!='structural_zero' else 'selection zero');continue
                            if status.startswith('unavailable'):statuses.append('unavailable');continue
                            if status!='resolved':statuses.append('unresolved');continue
                            ok=r['denominator_valid']=='1'
                            if ratio and not ok:statuses.append('mask');continue
                            v=float(r['display_ratio'] if ratio and l.K else r['weighted'])
                            ax.plot(k,v,'o',ms=4,markeredgecolor=names[tag][1],markerfacecolor=names[tag][1] if ok else 'none')
                            count+=1
                    ax.set_title(l.id().split('.',1)[1]+('   [GeV⁻²]' if ratio and l.K==0 else ''),fontsize=10)
                    ax.set_xlim(-.025,1.035);ax.tick_params(labelsize=7)
                    ax.spines[['right','top']].set_visible(False)
                    if count:ax.axhline(0,color='.78',lw=.5);ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2))
                    else:
                        ax.set_yticks([]);ax.text(.5,.50,' / '.join(sorted(set(statuses))),transform=ax.transAxes,
                                                  ha='center',va='center',fontsize=8,color='.38')
                ax=axes.flat[-1];ax.axis('off')
                handles=[Line2D([],[],ls='',marker='o',ms=4,color=names[t][1],label=names[t][0]) for t in tags]
                ax.legend(handles=handles,loc='center left',fontsize=8,frameon=False)
                ax.text(.04,.05,'Open marker: source or\ndenominator mask' if not ratio else 'Common accepted denominators',transform=ax.transAxes,fontsize=8)
                fig.supxlabel('Transverse momentum k (GeV)',fontsize=11)
                fig.supylabel('Weighted harmonic (GeV⁻²)' if not ratio else 'Weighted harmonic / f₀₀',fontsize=11)
                pdf.savefig(fig)
                if page=='Canonical amplitudes':fig.savefig(OUT/f'canonical_{fl}.png',dpi=145)
                plt.close(fig)
if __name__=='__main__':main()
