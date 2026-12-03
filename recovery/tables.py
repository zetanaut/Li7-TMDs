"""Build the valence difference, scenario benchmark and benchmark checks from released coefficients."""
import csv
from collections import defaultdict
from pathlib import Path

from .checks import OUT


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open('w') as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def valence(rows):
    jam = {(r['xbar'], r['k_GeV'], r['label'], r['flavor']): r for r in rows
           if r['model'] == 'A-minimal_JAM22-v1'}
    result = []
    for (x, k, label, flavor), q in jam.items():
        if flavor not in ('u', 'd'):
            continue
        sea = jam[x, k, label, flavor + 'bar']
        diff = lambda key: float(q[key]) - float(sea[key])
        error = float(q['error']) + float(sea['error'])
        f, w = diff('f00'), diff('weighted')
        denom_label = label.split('.')[0] + '.f.00[0]'
        denom_err = sum(float(jam[x, k, denom_label, fl]['error']) for fl in [flavor, flavor+'bar'])
        ok = q['denominator_valid'] == sea['denominator_valid'] == '1' and f > 8*denom_err
        status = ('omitted_constituent_input' if q['status']=='omitted_constituent_input' else
                  'below_resolution' if abs(w)<=8*error else
                  'quadrature_limited' if error>.005*abs(w) else 'resolved')
        result.append(dict(q, flavor=flavor+'_v', weighted=w, raw_C=diff('raw_C'), f00=f,
                           error=error, error_over_abs_f00=error/abs(f) if f else '',
                           display_ratio=w/f if ok and status=='resolved' else '', denominator_valid=int(ok),
                           source_negative_fraction=max(float(q['source_negative_fraction']),float(sea['source_negative_fraction'])),
                           joint_min_eigenvalue='', matrix_error='', status=status))
    return result


def main():
    rows = read(OUT/'coefficients.csv')
    smoke = read(OUT/'smoke.csv')
    key = lambda r: tuple(r[k] for k in ('model','flavor','link','xbar','k_GeV','label'))
    index = {key(r):r for r in rows}
    assert len(index)==len(rows)==32256 and len(smoke)==6912
    assert all(index[key(r)]==r for r in smoke)
    val = valence(rows)
    save(OUT/'jam_valence.csv', val)
    groups = defaultdict(dict)
    for r in rows+val:
        if r['xbar']=='0.3' and r['k_GeV']=='0.45' and '-' not in r['link']:
            groups[r['model'],r['flavor']][r['label'].split('.',1)[1]]=r
    benchmark = []
    for (model,flavor), channels in groups.items():
        h = channels['g.30[0]']
        row = {k:h[k] for k in ['model','flavor','Q_GeV','link','f00','weighted','error','display_ratio',
                                 'source_negative_fraction','outside_fit_fraction','joint_min_eigenvalue','denominator_valid']}
        row['weighted_g30']=row.pop('weighted')
        row['error_g30']=row.pop('error')
        for name in ['f.31[1]','f.32[2]','f.33[3]','h.33[1]','h.33[5]']:
            ch=channels.get(name,{})
            row[name]=ch.get('weighted','')
            row[name+'_status']=ch.get('status','different_species')
        benchmark.append(row)
    save(OUT/'representative.csv', benchmark)
    alt=read(Path('results/phase2/alternative_summary.csv'))
    save(OUT/'independent_benchmark.csv',alt)


if __name__=='__main__':
    main()
