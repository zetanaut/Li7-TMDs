"""Publication plots from directly computed dense quadrature tables. No splines.
Run from any directory; input and output paths are relative to this script.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MaxNLocator,ScalarFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
root=Path(__file__).resolve().parents[1];out=root/'figures';data=Path(__file__).resolve().parent/'data'
results=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True);results.mkdir(exist_ok=True)
d=pd.read_csv(data/'dense_curves.csv.gz');old=pd.read_csv(data/'octupoles.csv.gz');d=d.drop_duplicates(['model','flavor','xbar','k_GeV','label','width'])
# The axial-only down-valence upper branch is a documented selection zero.
zero_data=pd.read_csv(data/'octupole_x030.csv.gz')
zero_rows=zero_data[(zero_data.flavor=='d')&(zero_data.label=='quark.h.33[4]')&(zero_data.scenario=='tree')]
assert len(zero_rows)>0 and zero_rows.status.eq('axial_pretzelosity_zero').all()
# Reference comparison at overlapping points. Preserve all archived rejection masks on central curves.
keys=['model','flavor','xbar','k_GeV','label']; prior=old[old.plot_link.isin(['[+]','[+,+]']) & old.model.isin(d.model.unique())].copy()
for c in ['xbar','k_GeV']:
    d[c]=d[c].round(12);prior[c]=prior[c].round(12)
# f00 and amplitudes from identical central source; exact-match checks include original benchmark nodes.
merge=d[d.width==.11].merge(prior,on=keys,suffixes=('','_old')); valid=merge.amplitude_old.notna()
resid=abs(merge.loc[valid,'amplitude']-merge.loc[valid,'amplitude_old']); bound=8*(merge.loc[valid,'error']+merge.loc[valid,'error_old'])+1e-10
assert (resid<=bound).all(),merge.loc[valid].loc[resid>bound,keys]
print('Overlapping rows checked:',valid.sum(),'maximum absolute discrepancy:',resid.max())
# Numerical and density/fit/spectral screens. At a zero crossing, permit absolute plotting accuracy
# only for *band* variants; central curves retain original per-channel acceptance.
peak=d.groupby(['model','flavor','xbar','width']).f00.transform('max')
d['base']=(d.f00>8*d.f00_error)&(d.f00>=.01*peak)&((d.flavor!='g')|(d.outside_fit_fraction<=.01))
d['tree_good']=d.base&(d.negative_fraction<=.01)&(d.eig>=-8*d.matrix_error)
d['resolved']=(abs(d.amplitude)>8*d.error)&(d.error<=.005*abs(d.amplitude))
d['accepted']=d.resolved & np.where(d.model=='R1-Sivers-v1',d.base,d.tree_good)
p=prior[keys+['accepted_model_ratio','signed_ratio_to_tree']];d=d.merge(p,on=keys,how='left',indicator=True)
mask=(d.width==.11)&(d._merge=='both');d.loc[mask,'accepted'] &= np.where(d.loc[mask,'model']=='R1-Sivers-v1',d.loc[mask,'signed_ratio_to_tree'].notna(),d.loc[mask,'accepted_model_ratio'].notna())
d['density']=d.xbar/7*d.amplitude;d['ratio']=1e3*d.amplitude/d.f00
d.to_csv(results/'dense_curves_screened.csv.gz',index=False)
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],'mathtext.fontset':'stix','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'legend.fontsize':9,'xtick.labelsize':9,'ytick.labelsize':9,'pdf.fonttype':42,'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'xtick.major.size':3.5,'ytick.major.size':3.5,'xtick.minor.size':2,'ytick.minor.size':2,'lines.linewidth':1.15,'figure.dpi':160,'savefig.facecolor':'white'})
styles=[dict(color='#202020',ls='-'),dict(color='#b52b2d',ls=(0,(5,2.5))),dict(color='#2365aa',ls=(0,(1.25,2.3)))]
xs=[.12,.30,.45];ks=[.16,.45,.80];gtags=[f'g.3{m}[{m}]' for m in range(4)];htags=['h.30[1]','h.31[0]','h.31[2]','h.32[1]','h.32[3]','h.33[2]','h.33[4]'];ftags=[f'f.3{m}[{m}]' for m in range(1,4)]
def name(tag,parton):
 c,rest=tag.split('.');km,n=rest.split('[');n=int(n[:-1]);sup=parton+(f'[{n}]' if c=='h' else '');return rf'{c}_{{{km}}}^{{{sup}}}'
def lab(tag,parton,quantity):
 c,rest=tag.split('.');km,n=rest.split('[');n=int(n[:-1]);m=int(km[-1]);fac=r'\frac{1}{2}' if c=='h' and m>0 and n==m+1 else ''
 p=(r'\frac{k_T}{M_A}' if n==1 else rf'\left(\frac{{k_T}}{{M_A}}\right)^{{{n}}}' if n else '')
 return '$'+(r'x_A\,'+fac+p+name(tag,parton) if quantity=='density' else r'10^3 w_{'+name(tag,parton)+r'}/f_{00}^{\rm tree}')+'$'
def get(model,fl,tag):return d[(d.model==model)&(d.flavor==fl)&(d.label==('gluon.' if fl=='g' else 'quark.')+tag)]
def draw(ax,z,style,mode,fix,qty,band=False):
 xf,ff=('k_GeV','xbar') if mode=='k' else ('xbar','k_GeV');z=z[np.isclose(z[ff],fix,rtol=0,atol=1e-10)]
 q=z[z.width==.11].sort_values(xf);xx=q[xf].values;xx=xx**2 if mode=='k' else xx
 y=q[qty].where(q.accepted).values
 if band:
  p=z.pivot(index=xf,columns='width',values=qty).reindex(q[xf]);good=z.pivot(index=xf,columns='width',values='accepted').reindex(q[xf])
  if all(a in p.columns for a in [.09,.11,.13]):
   ok=good[[.09,.11,.13]].fillna(False).all(axis=1).values
   low=p[[.09,.11,.13]].min(axis=1).where(ok);high=p[[.09,.11,.13]].max(axis=1).where(ok)
   ax.fill_between(xx,low,high,color=style['color'],alpha=.12,linewidth=0,zorder=1)
 ax.plot(xx,y,**style,zorder=3)
 return np.isfinite(y).sum()
def prep(ax,right=False):
 ax.axhline(0,color='.65',lw=.5,zorder=0);ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3));f=ScalarFormatter(useMathText=True);f.set_powerlimits((-2,2));f.set_useOffset(False);ax.yaxis.set_major_formatter(f);ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2));ax.margins(y=.12)
 if right:ax.yaxis.tick_right();ax.yaxis.set_offset_position('right')
def save(fig,n):fig.savefig(out/(n+'.pdf'));plt.close(fig)
def legend(fig,items,labels,y=.965,anchor=.5):fig.legend([Line2D([0],[0],**s) for s in items],labels,loc='upper center',bbox_to_anchor=(anchor,y),ncol=len(labels),frameon=False,handlelength=1.65,columnspacing=.65,handletextpad=.35,fontsize=8 if anchor!=.5 else 9)
def two_slice(tags,model,qty,n):
 fig,axes=plt.subplots(len(tags),2,figsize=(6.8,1.53*len(tags)+.95),squeeze=False,sharex='col');fig.subplots_adjust(left=.12,right=.89,bottom=.09,top=.88,wspace=.19,hspace=.36)
 fig.text(.31,.99,r'Fixed $\bar{x}$',ha='center',va='top');fig.text(.70,.99,r'Fixed $k_T$',ha='center',va='top')
 legend(fig,styles,[rf'$\bar x={x:.2f}$' for x in xs],.95,.30);legend(fig,styles,[rf'${k:.2f}$ GeV' for k in ks],.95,.71)
 for r,t in enumerate(tags):
  for j,mode in enumerate(['k','x']):
   ax=axes[r,j]
   for i,v in enumerate(xs if mode=='k' else ks):draw(ax,get(model,'g',t),styles[i],mode,v,qty,band=(mode=='k' and v==.30 and qty=='density'))
   prep(ax,j==1);ax.set_title(lab(t,'g',qty),pad=3,fontsize=10.5);ax.set_xlim((0,1) if mode=='k' else (.05,.45));ax.xaxis.set_major_locator(MaxNLocator(5))
 axes[-1,0].set_xlabel(r'$k_T^2\;[\mathrm{GeV}^2]$');axes[-1,1].set_xlabel(r'$\bar x=7x_A$');fig.text(.018,.49,r'Weighted TMD $[\mathrm{GeV}^{-2}]$' if qty=='density' else 'Dimensionless ratio',rotation=90,va='center');save(fig,n)
def quark_grid(tags,n,qty='density'):
 rows=(len(tags)+1)//2;fig,axes=plt.subplots(rows,2,figsize=(6.8,1.57*rows+.65),squeeze=False,sharex=True);fig.subplots_adjust(left=.12,right=.89,bottom=.12 if rows==2 else .075,top=.87 if rows==2 else .925,wspace=.19,hspace=.36);legend(fig,styles[:2],[r'$u_v$',r'$d_v$'],.99)
 for i,t in enumerate(tags):
  ax=axes.flat[i]
  for j,fl in enumerate(['u','d']):
   if fl=='d' and t=='h.33[4]':
    z=get('A-BCR08_tree-v1',fl,t);z=z[np.isclose(z.xbar,.30,rtol=0,atol=1e-10)&(z.width==.11)].sort_values('k_GeV')
    ax.plot(z.k_GeV.values**2,np.where(z.tree_good,0.,np.nan),**styles[j],zorder=3)
    ax.text(.96,.82,r'$d_v=0$ (axial spectator)',transform=ax.transAxes,ha='right',fontsize=8.5)
   else:draw(ax,get('A-BCR08_tree-v1',fl,t),styles[j],'k',.30,qty,band=qty=='density')
  prep(ax,i%2==1);ax.set_title(lab(t,'q',qty),pad=3,fontsize=10.5);ax.set_xlim(0,1);ax.xaxis.set_major_locator(MaxNLocator(5))
 for i in range(len(tags),rows*2):axes.flat[i].axis('off')
 for j in range(2):
  i=max(i for i in range(len(tags)) if i%2==j);axes.flat[i].tick_params(labelbottom=True);axes.flat[i].set_xlabel(r'$k_T^2\;[\mathrm{GeV}^2]$')
 fig.text(.018,.49,r'Weighted TMD $[\mathrm{GeV}^{-2}]$' if qty=='density' else 'Dimensionless ratio',rotation=90,va='center');save(fig,n)
two_slice(gtags,'R1-tree-v1','density','li7_gluon_helicity');quark_grid(gtags,'li7_quark_helicity');quark_grid(htags,'li7_quark_octupoles')

(results/'retained_validation.json').write_text(json.dumps({
 'archived_overlap_rows_checked':int(valid.sum()),
 'maximum_overlap_absolute_difference':float(resid.max()),
 'all_overlap_checks_within_numerical_bound':bool((resid<=bound).all()),
 'down_valence_upper_branch_status':'axial_pretzelosity_zero',
 'selection_zero_status_records_checked':int(len(zero_rows)),
 'nonzero_curve_data_changed':False,
 'interpolation_or_smoothing_applied':False,
 'figure_width_inches':6.8
},indent=2)+'\n')
