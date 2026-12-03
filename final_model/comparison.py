"""Matched central PDF comparisons, replica summaries and nuclear ablations."""
from pathlib import Path
import numpy as np
from .tables import OUT, read, write, JAM

P2=Path('results/phase2')

def main():
    alt={r['flavor']:r for r in read(P2/'alternative_summary.csv')}
    reps={r['flavor']:r for r in read(P2/'pdf_intervals.csv') if r['xbar']=='0.3' and r['k']=='0.45'}
    jam={r['flavor']:r for r in read(Path('results/phase2_recovery/representative.csv')) if r['model']==JAM}
    result=[]
    for fl in ('u','d','g','u_v','d_v'):
        a=alt[fl[0]]
        sea=alt[fl[0]+'bar'] if fl.endswith('_v') else None
        f=float(a['f00'])-(float(sea['f00']) if sea else 0)
        w=float(a['g30'])-(float(sea['g30']) if sea else 0)
        assert a['central_ratio'] and (not sea or sea['central_ratio'])
        j=jam[fl]
        for model,d,v,interval in [(JAM,float(j['f00']),float(j['weighted_g30']),reps.get(fl,{})),
                                    ('BDSSV24/NNPDF4.0',f,w,{} if sea else a)]:
            result.append(dict(model=model,flavor=fl,Q_GeV=2.49622,xbar=.30,k_GeV=.45,f00=d,
                         weighted_g30=v,ratio=v/d,replica_q16=interval.get('indep_q16',''),
                         replica_q84=interval.get('indep_q84','')))
    write('helicity_benchmark.csv',result)
    data=[]
    for a in read(P2/'mechanisms.csv'):
        if a['k_or_integrated']=='0.45' and a['flavor'] in ('u','d','g'):
            for name in ('neither','longitudinal','transverse','both','interaction'):
                data.append(dict(flavor=a['flavor'],study='motion',variant=name,value=a[name],units='GeV^-2'))
    z=np.load(P2/'sensitivity.npz')
    for i,(name,x,k) in enumerate(zip(z['model'],z['xbar'],z['k'])):
        if x!=.30 or k!=.45 or name not in ('HO','WS','both_0.09','both_0.13','beta_0.15','beta_0.4'):continue
        for fl in ('u','d','g'):
            v=z['weighted'][i,list(z['flavors']).index(fl)]
            data.append(dict(flavor=fl,study='nuclear',variant=name,value=v[18]/v[0],units='ratio'))
    write('sensitivity.csv',data)


if __name__=='__main__':
    main()
