"""Run the nuclear_model profile in an isolated evidence directory."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
from uuid import uuid4
import numpy as np
from .checks import checks,physical_checks
from .inputs import AnalyticFixture,JamGrid
from .impulse import Model,calculate,project
from .moments import sum_rules,momentum_above_one
from .produce import manifest,digest

def run(root,jam,config,review):
    if not __debug__:
        raise RuntimeError('validation requires assertions enabled')
    out=root/f'nuclear-{uuid4().hex}'
    out.mkdir(parents=True)
    backend=JamGrid(jam)
    cfg=json.loads(config.read_text());m=Model(**cfg['reference'])
    report=manifest(config,backend)
    report.update(profile='nuclear_model',status='RUNNING')
    path=out/'manifest.json'
    path.write_text(json.dumps(report,indent=2))
    try:
        report['benchmarks']=checks()
        report['sums']={}
        for key,b,width in [('fixture',AnalyticFixture(),.18),('JAM',backend,m.ap)]:
            for mode in cfg['modes']:
                result=sum_rules(b,replace(m,ap=width,ass=.16 if key=='fixture' else m.ass,mode=mode))
                result['momentum_above_xbar_one']=momentum_above_one(b,replace(m,ap=width,ass=.16 if key=='fixture' else m.ass,mode=mode))
                report['sums'][f'{key}_{mode}']=result
                assert abs(result['proton_count']-3)<1e-7 and abs(result['neutron_count']-4)<1e-7
                assert max(abs(x) for row in result['local_quark_moments'].values() for x in row)<1e-7
                if key=='fixture':
                    assert abs(result['nucleon_momentum']-1)<1e-8
                    assert abs(result['nuclear_uv']-10)<1e-6
        report['wide_cutoff_audit']={str(cut):sum_rules(AnalyticFixture(),replace(m,ap=.24,ass=.24,cutoff=cut)) for cut in (.85,1.1)}
        # Test support with a positive input; record signed NLO tails independently.
        assert project(calculate(1.15,.45,m,AnalyticFixture()))[0,0,0]>0
        report['superfast_f00_at_1p15_k0p45']=dict(zip(backend.flavors,
            project(calculate(1.15,.45,m,backend))[0,:,0]))
        assert not calculate(1.15,.45,replace(m,mode='frozen'),backend).any()
        report['physical_checks']=physical_checks(backend,m)
        # Signed NLO inputs, including their large-x behavior, are retained verbatim.
        xn=np.geomspace(backend.x[0],1,2000);f,g=backend(xn)
        report['grid_admissibility']={fl:dict(samples=len(xn),negative_f=int(np.sum(f[:,0,i]<0)),
            violates_helicity=int(np.sum(abs(g[:,0,i])>f[:,0,i]))) for i,fl in enumerate(backend.flavors)}
        production=json.loads((review/'manifest.json').read_text())
        for name,sha in production['artifacts'].items():
            if digest(review/name)!=sha:
                raise ValueError(f'artifact digest mismatch: {name}')
        if production['config_sha256']!=report['config_sha256']:
            raise ValueError('production configuration mismatch')
        data=np.load(review/'grid.npz');x=cfg['xbar'].index(.3);k=cfg['k_GeV'].index(.45)
        np.testing.assert_allclose(project(calculate(.3,.45,m,backend,'plus',cfg['orders'][-1]))[0],
            data['weighted'][0,2,x,k],atol=1e-13,rtol=1e-12)
        assert np.isfinite(data['weighted']).all() and np.isfinite(data['error']).all()
        for source in ('impulse.py','inputs.py','spin.py','produce.py'):
            if production['code_sha256'][source]!=report['code_sha256'][source]:
                raise ValueError(f'stale production code: {source}')
        report['grid_sha256']=digest(review/'grid.npz')
        report['status']='PASS'
    except BaseException:
        report['status']='FAILED'
        raise
    finally:
        path.write_text(json.dumps(report,indent=2)+'\n')
        print(path,report['status'],flush=True)
    return path

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile',choices=['nuclear_model'],default='nuclear_model')
    p.add_argument('--output-root',type=Path,default=Path('validation_runs'))
    p.add_argument('--jam-repo',type=Path,required=True)
    p.add_argument('--distributions','--review',dest='distributions',type=Path,default=Path('results/nuclear_model/distributions'))
    p.add_argument('--config',type=Path,default=Path(__file__).with_name('config.json'))
    args=p.parse_args();run(args.output_root,args.jam_repo,args.config,args.distributions)
