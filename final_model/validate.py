"""Finalization checks specific to the existing grid and the new derived diagnostics."""
from collections import Counter
import hashlib
import json
import numpy as np
from nuclear_model.spin import projector
from phase2.convolution import direct,Spectator,weighted
from phase2.production import MODEL
from .tables import OUT,BASE,read,BCR,BCRT,RT,TAB,EQ,SIV


def main():
    rows=read(OUT/'octupoles.csv')
    originals=read(BASE/'coefficients.csv')+read(BASE/'jam_valence.csv')
    key=lambda r:tuple(r[k] for k in ('model','flavor','link','xbar','k_GeV','label'))
    ref={key(r):r for r in originals if r['K']=='3'}
    for r in rows:
        original=ref[key(r)]
        assert all(r[k]==v for k,v in original.items())
        if r['signed_ratio_to_tree']:
            assert r['model'] in [BCR,SIV,EQ,TAB] and int(r['f00_positive_resolved'])
            assert r['source_fit_screen'] in ['native_domain_only','pass'] and int(r['density_floor_pass'])
            np.testing.assert_allclose(float(r['signed_ratio_to_tree']),float(r['link_amplitude'])/float(r['tree_f00']))
        if r['final_status']=='resolved':
            assert abs(float(r['weighted']))>8*float(r['error']) and float(r['error'])<=.005*abs(float(r['weighted']))
        if r['final_status'].startswith('unavailable'):
            assert r['link_amplitude']==r['accepted_model_ratio']==r['signed_ratio_to_tree']==''
    lookup={(r['model'],r['flavor'],r['xbar'],r['k_GeV'],r['plot_link'],r['label']):r for r in rows}
    assert len(lookup)==len(rows) and len(ref)==sum(r['link_provenance']=='archived' for r in rows)
    b=Spectator('quark',.3)
    past=weighted(direct(.30,.45,MODEL,b,(36,24,24),link=-1),b.flavors)
    discrepancy=0.
    for i,fl in enumerate(b.flavors):
        for j,lab in enumerate(projector('quark')[0]):
            if lab.K!=3:continue
            r=lookup[BCR,fl,'0.3','0.45','[-]',lab.id()]
            discrepancy=max(discrepancy,abs(past[i,j]-float(r['link_amplitude']))/float(r['f00']))
    assert discrepancy<1e-12
    for r in rows:
        if r['model']==TAB and '.f.' in r['label']:
            for other in (SIV,EQ):
                alt=lookup[other,'g',r['xbar'],r['k_GeV'],r['plot_link'],r['label']]
                assert r['link_amplitude']==alt['link_amplitude']
    benchmark=read(OUT/'benchmark_octupoles.csv')
    counts=Counter(r['flavor'] for r in benchmark)
    assert counts=={'u':14,'d':14,'g':14}
    for tag,n in [(BCRT,3),(RT,10)]:
        slots={r['label'] for r in benchmark if r['model']==tag and r['final_status'] in ('zero_input_tree','structural_zero')}
        assert len(slots)==n
    native=read(OUT/'native_moments.csv')
    assert max(abs(float(r['moment'])) for r in native)<1e-8
    inputs=[BASE/'coefficients.csv',BASE/'jam_valence.csv',BASE/'representative.csv',
            *[BASE.parent/'phase2'/f for f in ['sensitivity.npz','mechanisms.csv','alternative_summary.csv','pdf_intervals.csv']]]
    evidence=dict(base='6b1882fa8679aa07fa7761ac996b4d481fc89e01',derived_rows=len(rows),preserved_archive_rows=len(ref),
                  scoped_grid_cells=42,primary_benchmark=dict(counts),bcr_past_direct_max_over_f00=discrepancy,
                  native_max_moment_residual=max(abs(float(r['moment'])) for r in native),
                  sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs})
    (OUT/'validation.json').write_text(json.dumps(evidence,indent=2)+'\n')


if __name__=='__main__':
    main()
