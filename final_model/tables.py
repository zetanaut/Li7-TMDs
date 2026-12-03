"""Derive review columns without changing a reviewed coefficient or mask."""
import csv
import math
from pathlib import Path

OUT = Path('results/final_model')
BASE = Path('results/phase2_recovery')
BCRT, BCR = 'A-BCR08_tree-v1', 'A-BCR08-v1'
RT, SIV, TAB, EQ = 'R1-tree-v1','R1-Sivers-v1','R1-Table7-v1','R1-Eq42-v1'
JAM, PV = 'A-minimal_JAM22-v1','A-PVGlue20-v1'
TREE = {BCR:BCRT, SIV:RT, TAB:RT, EQ:RT}
PRIMARY = [BCRT, RT]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (OUT/name).open('w') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def key(r):
    return tuple(r[k] for k in ('model','flavor','link','Q_GeV','xbar','k_GeV'))


def derive():
    rows = read(BASE/'coefficients.csv') + read(BASE/'jam_valence.csv')
    den = {key(r):r for r in rows if '.f.00[0]' in r['label']}
    peak = {}
    for group,r in den.items():
        peak[group[:-1]] = max(peak.get(group[:-1],0.),float(r['f00']))
    result = []
    for r in rows:
        if r['K']!='3':
            continue
        group = key(r)
        model,fl,link,Q,x,k = group
        f,ef = float(r['f00']),float(den[group]['error'])
        norm = math.isfinite(f) and f>0 and f>8*ef
        tail = f >= .01*peak[group[:-1]]
        frac = r['outside_fit_fraction']
        fit = ('pass' if float(frac)<=.01 else 'fail') if frac else ('native_domain_only' if model in [BCR,BCRT] else 'unknown')
        nuc = ('pass' if float(r['joint_min_eigenvalue'])>=-8*float(r['matrix_error']) else 'fail') if r['matrix_error'] else 'difference'
        spectral = 'pass' if float(r['source_negative_fraction'])<=.01 else 'fail'
        status = r['status']
        if model==JAM and '.g.33[3]' in r['label']:
            status='structural_zero'
        if model==BCRT and int(r['reversal_sign'])==-1:
            status='zero_input_tree'
        amp = 0. if status in ('structural_zero','zero_input_tree','omitted_constituent_input') else r['weighted']
        if status=='structural_zero':
            assert abs(float(r['weighted']))<=8*float(r['error'])
        accepted = bool(int(r['denominator_valid'])) and norm and tail
        allowed = status in ('structural_zero','zero_input_tree','omitted_constituent_input','resolved')
        physical = float(amp)/f if model in PRIMARY+[JAM,PV] and allowed and accepted else ''
        matched,delta,ratio = '','',''
        if model in TREE:
            t=den[(TREE[model],*group[1:])]
            matched=float(t['f00'])
            delta=abs(f-matched)
            assert delta<=8*(ef+float(t['error']))
            if norm and matched>8*float(t['error']) and tail and fit in ('pass','native_domain_only') and status in ('structural_zero','resolved'):
                ratio=float(amp)/matched
        extra=dict(final_status=status,f00_error=ef,f00_positive_resolved=int(norm),density_floor_pass=int(tail),
                   source_fit_screen=fit,source_spectral_screen=spectral,nuclear_spectral_screen=nuc,
                   tree_f00=matched,tree_f00_abs_difference=delta,amplitude=amp,
                   abs_extracted=abs(float(r['weighted'])) if r['weighted'] else '',
                   accepted_model_ratio=physical,signed_ratio_to_tree=ratio)
        result.append(dict(r,**extra,plot_link=link,link_provenance='archived',link_amplitude=amp))
        if model==BCR:
            sign=int(r['reversal_sign'])
            result.append(dict(r,**{**extra,'signed_ratio_to_tree':sign*ratio if ratio!='' else ''},
                               plot_link='[-]',link_provenance='exact reversal of archived [+]; tree is link-even',
                               link_amplitude=sign*float(amp) if amp!='' else ''))
    write('octupoles.csv',result)
    benchmark=[r for r in result if r['model'] in PRIMARY and r['xbar']=='0.3' and r['k_GeV']=='0.45' and '+' in r['link']]
    assert len(benchmark)==42
    fields=['flavor','model','Q_GeV','link','label','amplitude','error','f00','accepted_model_ratio','final_status',
            'source_fit_screen','source_spectral_screen','nuclear_spectral_screen']
    write('benchmark_octupoles.csv',[{k:r[k] for k in fields} for r in benchmark])
    return result


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    derive()
