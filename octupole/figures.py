"""Vector figures from the screened, directly integrated coefficient table."""
import csv
import gzip
from collections import defaultdict
from pathlib import Path
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from nuclear_model.spin import projector
from octupole.dense_grid import XS,KS,FIX_X,FIX_K

OUT=Path("octupole/figures")
COLORS=["#235681","#6696b4","#414141","#bf8270","#9a3827"]
COUPLINGS=(-.414,-.207,0,.207,.414)
BAND="#ddd6ba"
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral"],"mathtext.fontset":"stix",
    "font.size":10,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.65,
    "axes.labelsize":10,"axes.titlesize":12,"pdf.fonttype":42,
    "axes.formatter.use_mathtext":True,"savefig.facecolor":"white"})
def symbol(l):
    suffix = rf"^{{[{l.n}]}}" if l.channel == "h" else ""
    return "$" + rf"{l.channel}_{{{l.K}{l.m}}}" + suffix + "$"
def flavor(fl):
    return {"g":"WW gluon","u":"Up valence","d":"Down valence"}[fl]
def load():
    by=defaultdict(dict)
    with gzip.open("octupole/coefficients.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            index=r["scenario"],float(r["width_GeV"]),float(r["xbar"]),float(r["k_GeV"])
            value=float(r["xA_weighted_future"])
            if r["status"] in ("axial_pretzelosity_zero","dirac_angular_selection","no_odd_constituent_helicity","tree_link_odd_zero"):
                value=0.
            by[r["flavor"],r["label"]][index]=value if r["display_ok"]=="1" else np.nan
    return by
def style(fl,l):
    odd=(l.K+(l.channel!="f" and not(fl=="g" and l.channel=="h")))%2
    if fl=="g" and odd:
        return [(f"cP={c:+.3f}",color,ls,rf"$c_P={c:+.3f}$" if c else r"$c_P=0$")
                for c,color,ls in zip(COUPLINGS,COLORS,["-","--",":","--","-"])]
    if not odd:
        return [("tree","#204f68","-","Tree")]
    return [("signed","#204f68","-",r"BCR08 $\alpha_s=0.30$")]
def plot(ax,by,fl,l,fixed,axis):
    table=by[fl,l.id()]
    sweep=KS if axis=="k" else XS
    def series(tag,w):
        points=((fixed,k) for k in sweep) if axis=="k" else ((x,fixed) for x in sweep)
        return np.array([table[tag,w,x,k] for x,k in points])
    xx=sweep**2 if axis=="k" else sweep
    runs=style(fl,l)
    values=np.stack([series(runs[-1][0],w) for w in (.09,.11,.13)])
    ax.fill_between(xx,values.min(axis=0),values.max(axis=0),color=BAND,linewidth=0)
    for tag,color,ls,_ in runs:
        yy=series(tag,.11)
        if fl=="d" and l.id()=="quark.h.33[4]":
            ax.plot(xx,np.where(np.isfinite(yy),0.,np.nan),color=color,lw=1)
            ax.text(.5,.74,"Axial-spectator zero",ha="center",transform=ax.transAxes,fontsize=9)
            break
        ax.plot(xx,yy,color=color,ls=ls,lw=1.35)
    if not any(np.any(np.isfinite(series(r[0],.11))) for r in runs):
        ax.text(.5,.5,"Below display threshold",ha="center",transform=ax.transAxes,fontsize=9)
    ax.axhline(0,color=".65",lw=.45,zorder=0)
    ax.ticklabel_format(axis="y",style="sci",scilimits=(-2,2),useOffset=False)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.set_xlim(xx[0],xx[-1])
    ax.set_xlabel(r"$k_T^2$  (GeV$^2$)" if axis=="k" else r"$\bar{x}=7x_A$")
    ax.set_ylabel(r"$x_A w_\nu$  (GeV$^{-2}$)")
def legend(fig,runs):
    h=[Line2D([],[],color=c,ls=ls,lw=1.6,label=name) for _,c,ls,name in runs]
    label=r"HO widths 0.09–0.13 GeV" + (r" at $c_P=+0.414$ GeV$^2$" if len(runs)>1 else "")
    h.append(Patch(color=BAND,label=label))
    fig.legend(handles=h,title=r"$c_P$ in GeV$^2$" if len(runs)>1 else None,loc="lower center",bbox_to_anchor=(.52,.017),ncol=len(h),frameon=False,
               handlelength=1.8,columnspacing=1.0,fontsize=9)
def header(fig,title,sub):
    fig.text(.077,.954,title,ha="left",va="top",fontsize=18)
    fig.text(.078,.88,sub,ha="left",va="top",fontsize=10,color="#41484b")
def sheet(by,fl,l):
    fig,axes=plt.subplots(2,3,figsize=(11.4,6.7))
    fig.subplots_adjust(left=.09,right=.975,bottom=.16,top=.74,wspace=.45,hspace=.8)
    scale=r"$Q=1.64$ GeV  •  $[+,+]$" if fl=="g" else r"$Q^2=0.30$ GeV$^2$  •  $[+]$"
    header(fig,flavor(fl)+"   "+symbol(l),scale+
           r"    •    $w_\nu=c_n(k_T/M_A)^n C_\nu$    •    Central HO width 0.11 GeV")
    for j in range(3):
        for row,fixed,axis in ((0,FIX_X[j],"k"),(1,FIX_K[j],"x")):
            ax=axes[row,j]
            plot(ax,by,fl,l,fixed,axis)
            ax.set_title(rf"$\bar x={fixed:.2f}$" if row==0 else rf"$k_T={fixed:.2f}$ GeV")
    legend(fig,style(fl,l))
    return fig
def candidates(by):
    with PdfPages(OUT/"candidate_figures.pdf") as pdf:
        for group in ("linearity","gluon_number","quark_number"):
            quark=group=="quark_number"
            channel="h" if group=="linearity" else "f"
            species="quark" if quark else "gluon"
            entries=[(fl,l) for fl in (("u","d") if quark else ("g",)) for l in projector(species)[0]
                     if l.K==3 and l.channel==channel]
            rows=1 if group=="gluon_number" else 2
            cols=4 if group=="linearity" else 3
            fig,axes=plt.subplots(rows,cols,figsize=(12.6,7.2 if rows==2 else 4.9),squeeze=False)
            fig.subplots_adjust(left=.083,right=.978,bottom=.16 if rows==2 else .23,top=.75 if rows==2 else .67,
                                wspace=.55,hspace=.87)
            title={"linearity":"Gluon linear polarization octupoles","gluon_number":"Octupole TMDs for unpolarized gluons","quark_number":"Octupole TMDs for unpolarized valence quarks"}[group]
            header(fig,title,r"$\bar x=0.30$    •    "+
                   (r"BCR08, $Q^2=0.30$ GeV$^2$, $[+]$" if quark else r"Restricted emission, $Q=1.64$ GeV, $[+,+]$")+
                   r"    •    Single-exchange estimates    •    $w_\nu=c_n(k_T/M_A)^n C_\nu$")
            for ax,(fl,l) in zip(axes.flat,entries):
                plot(ax,by,fl,l,.3,"k")
                ax.set_title((flavor(fl)+"   " if quark else "")+symbol(l))
            for ax in list(axes.flat)[len(entries):]:
                ax.remove()
            legend(fig,style(*entries[0]))
            pdf.savefig(fig)
            plt.close(fig)
def main():
    by=load()
    OUT.mkdir(exist_ok=True)
    (OUT/"individual").mkdir(exist_ok=True)
    (OUT/"retained").mkdir(exist_ok=True)
    for name in ("li7_quark_helicity","li7_quark_octupoles","li7_gluon_helicity"):
        shutil.copyfile(Path("models/lithium7/figures")/(name+".pdf"),OUT/"retained"/(name+".pdf"))
    candidates(by)
    with PdfPages(OUT/"full_atlas.pdf") as atlas:
        for fl in ("g","u","d"):
            for l in projector("gluon" if fl=="g" else "quark")[0]:
                fig=sheet(by,fl,l)
                atlas.savefig(fig)
                if l.K==3:
                    fig.savefig(OUT/"individual"/f"{fl}_{l.channel}_{l.K}{l.m}_n{l.n}.pdf")
                plt.close(fig)
    print("96 atlas pages, 42 individual octupoles, 3 candidate pages, 3 retained baseline PDFs")
if __name__=="__main__":
    main()
