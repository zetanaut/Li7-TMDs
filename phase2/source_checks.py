"""Independent digitized ordinates and collinear integrals at native scale."""
import csv,json
from scipy.integrate import quad_vec
import numpy as np
from .native import M,bcr,gluon_even
from .gluon_odd import odd
from .production import OUT

def check():
    rows=list(csv.DictReader((OUT/'source_figure_points.csv').open()))
    for r in rows:
        t=float(r['abscissa']);x=.1 if r['x']=='varies' else float(r['x'])
        j=0 if r['flavor']=='u' else 1
        if r['source']=='BCR08':
            if 'first_moment' in r['ordinate']:
                val=quad_vec(lambda s:np.pi*t*s*bcr(t,s,.3)[j,7]/(2*M*M),0,np.inf)[0]
            else:val=x*bcr(x,t*t,.3)[j,3]
        elif r['source']=='PVGlue20':
            i=['xf1','xg1L','xg1T','xh1perp'].index(r['ordinate'])
            val=x*gluon_even(x,t,96)[i]
        else:
            base,_,variant=r['ordinate'].partition('_')
            i=['f1Tp','h1','h1Lp','h1Tp'].index(base)
            val=x*(np.sqrt(t)/M)**[1,1,2,3][i]*odd(x,t,96,48,restricted=bool(variant))[i]
        ref=float(r['published']);delta=abs(val-ref)
        r.update(calculated=val,absolute_difference=delta,relative_difference=delta/max(abs(ref),1e-50),
                 within_5pct_or_digitization=delta<=.05*abs(ref)+float(r['half_point_y']))
    with (OUT/'source_checks.csv').open('w') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    v=quad_vec(lambda x: np.stack([np.pi*quad_vec(lambda t:bcr(x,t,.3)[:,0],0,np.inf)[0]*n
                                   for n in (1,x)]),0,1)[0]
    col={str(x):(np.pi*quad_vec(lambda t:gluon_even(x,t,96),0,np.inf)[0]).tolist() for x in [.001,.1,.3]}
    (OUT/'native_integrals.json').write_text(json.dumps(dict(bcr_valence_integrals=v[0].tolist(),
        bcr_valence_momentum=v[1].tolist(),bcr_total_momentum=v[1].sum(),pvglue_order=['f1','g1L','g1T','h1perp'],
        pvglue_collinear=col),indent=2))
if __name__=='__main__':check()
