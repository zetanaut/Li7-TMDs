"""Nine-point smoke report first, then reuse its cells in the 6 by 7 release."""
import argparse,csv,gzip
from dataclasses import replace
import itertools
import numpy as np
from nuclear_model.impulse import MA
from nuclear_model.spin import joint,projector
from phase2.production import MODEL
from phase2.convolution import direct,weighted
from phase2.report import reversal
from .model import Restricted,IDS
from .checks import OUT

SMOKE=list(itertools.product([.12,.30,.45],[.16,.45,.80]))
GRID=list(itertools.product([.05,.12,.20,.30,.45,.60],[.02,.16,.25,.45,.65,.80,1.]))
def calculate(x,k):
    b=Restricted();sp='gluon'
    def integrate(order=(36,24,24),limit=1.3,m=MODEL,backend=b,link=1):
        return direct(x,k,m,backend,order,limit,link=link)
    ref=integrate()
    w=weighted(ref,b.flavors)
    other=[integrate(o) for o in [(28,24,24),(36,18,24),(36,24,16)]]
    other.extend([integrate(limit=1.55),integrate(m=replace(MODEL,cutoff=1.1)),integrate(backend=Restricted(72))])
    errors=np.max([abs(weighted(v,b.flavors)-w) for v in other],axis=0)
    ro=96*np.finfo(float).eps*np.max(abs(ref),axis=(1,2))
    errors+=ro[:,None]
    matrix_e=np.max([[np.linalg.norm(joint(v[i]-ref[i],sp),2) for i in range(4)] for v in other],axis=0)+ro
    eig=np.linalg.eigvalsh(joint(ref,sp))[:,0]
    _,frac=direct(x,k,MODEL,b,(26,18,16),audit=True)
    labels,c,_,_=projector(sp)
    signs=np.array([reversal(l) for l in labels])
    minus=weighted(integrate(link=-1),b.flavors)
    assert np.max(abs(minus-w*signs)/w[:,:1])<2e-12
    rows=[]
    for i,tag in enumerate(IDS):
        f=w[i,0];valid=(frac[0,i]<=.01 and frac[1,i]<=.01 and eig[i]>=-8*matrix_e[i] and f>8*errors[i,0])
        for j,l in enumerate(labels):
            v=w[i,j];e=errors[i,j]
            structural=(l.channel=='g' and l.K%2==0) or (l.channel=='h' and l.K==3 and l.m>=2 and l.n==2+l.m)
            if structural:assert abs(v)<8*e
            absent=i==1 and l.channel=='h' and l.K%2==1 and not structural
            omitted=i==0 and reversal(l)<0
            status=('structural_zero' if structural else 'unavailable_linearity' if absent else
                    'zero_input_tree' if omitted else 'below_resolution' if abs(v)<=8*e else
                    'quadrature_limited' if e>.005*abs(v) else 'resolved')
            for link,amp in [('[+,+]',v),('[-,-]',minus[i,j])]:
                rows.append(dict(model=tag,Q_GeV=1.64,link=link,x_A=x/7,xbar=x,k_GeV=k,flavor='g',label=l.id(),
                    K=l.K,m=l.m,n=l.n,reversal_sign=signs[j],weighted='' if absent else amp,
                    raw_C='' if absent else amp/(c[j]*(k/MA)**l.n),f00=f,
                    display_ratio=amp/f if valid and status=='resolved' else '',
                    error='' if absent else e,error_over_abs_f00='' if absent else e/f,source_negative_fraction=frac[0,i],
                    outside_fit_fraction=frac[1,i],joint_min_eigenvalue=eig[i],matrix_error=matrix_e[i],
                    denominator_valid=int(valid),status=status))
    return rows
def existing(cells):
    with gzip.open('results/phase2/coefficients.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            if (float(row['xbar']),float(row['k_GeV'])) not in cells:continue
            row['model']='A-'+row['model']+'-v1'
            yield row
def save(path,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');writer.writeheader();writer.writerows(rows)
def run(smoke):
    path=OUT/'smoke.csv'
    if smoke:
        rows=list(existing(SMOKE))
        for x,k in SMOKE:rows.extend(calculate(x,k))
        save(path,rows)
    else:
        with path.open() as f:rows=list(csv.DictReader(f))
        more=[c for c in GRID if c not in SMOKE]
        rows.extend(existing(more))
        for x,k in more:rows.extend(calculate(x,k))
        save(OUT/'coefficients.csv',rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--smoke',action='store_true');run(p.parse_args().smoke)
