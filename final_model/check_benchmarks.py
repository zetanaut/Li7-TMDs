"""Check both user-supplied extracts against the original archived rows."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np
from .tables import BASE, OUT, read


def main(folder):
    data=read(BASE/'coefficients.csv')
    key=lambda r:(r['model'],r['flavor'],r['link'],r['label'])
    index={key(r):r for r in data if r['xbar']=='0.3' and r['k_GeV']=='0.45'}
    ref=read(folder/'benchmark_octupoles.csv')
    err=0.
    for a in ref:
        b=index[key(a)]
        for col in ('status','denominator_valid','K','m','n'):
            assert a[col]==b[col]
        for col in ('weighted','error','f00','display_ratio','source_negative_fraction',
                    'outside_fit_fraction','joint_min_eigenvalue','Q_GeV'):
            if not a[col] or not b[col]:
                assert a[col]==b[col]
            else:
                err=max(err,abs(float(a[col])-float(b[col])))
                np.testing.assert_allclose(float(a[col]),float(b[col]),rtol=2e-14,atol=2e-15)
        if a['arithmetic_ratio_to_f00_percent']:
            np.testing.assert_allclose(float(a['arithmetic_ratio_to_f00_percent']),100*float(b['weighted'])/float(b['f00']),atol=2e-15)
    groups=defaultdict(list)
    for r in data:
        if r['K']=='3' and '+' in r['link']:
            groups[r['model'],r['flavor']].append(r)
    coverage=read(folder/'coverage.csv')
    for a in coverage:
        rows=groups[a['model'],a['flavor']]
        ok=[r for r in rows if r['denominator_valid']=='1']
        counts=lambda rs:len({(r['xbar'],r['k_GeV']) for r in rs})
        assert [len(rows),len(ok),counts(rows),counts(ok)]==[int(a[k]) for k in ('octupole_rows','passing_rows','grid_cells','passing_cells')]
    assert len(ref)==len({key(r) for r in ref})==168 and len(groups)==len(coverage)==20
    hashes={f:hashlib.sha256((folder/f).read_bytes()).hexdigest() for f in ('benchmark_octupoles.csv','coverage.csv')}
    (OUT/'benchmark_check.json').write_text(json.dumps(dict(benchmark_rows=len(ref),coverage_groups=len(coverage),
               max_abs_numeric_difference=err,sha256=hashes),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    main(p.parse_args().folder)
