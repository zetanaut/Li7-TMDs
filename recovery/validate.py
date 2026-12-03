"""Acceptance checks specific to the recovered constituent operator."""
import csv,json
import numpy as np
from sympy import Rational
from nuclear_model.spin import projector,joint
from nuclear_model.impulse import MA
from phase2.production import MODEL
from phase2.convolution import direct,weighted
from phase2.gluon_odd import odd
from correlator_foundations import map_matrix
from .checks import OUT,source
from .model import M,Restricted,radial,IDS

def main():
    labels,c,_,_=projector('gluon')
    b=Restricted();rows=[];worst=0.
    for x,t in [(x,t) for x in [.001,.1,.3,.6] for t in [.02,.1,.5]]:
        q=np.sqrt(t)*np.exp(.43j);p=np.array([q.real,q.imag]);S=np.array([.6,.8])
        eps=p[0]*S[1]-p[1]*S[0];ps=p@S
        low=-4*np.outer(p,p)/t-(np.outer(p,S)+np.outer(S,p))/ps+3*np.eye(2)
        high=np.eye(2)-(np.outer(p,S)+np.outer(S,p))/ps
        for link in [-1,1]:
            ops=b(np.array([x]),np.array([q]),MODEL,link)[0]
            r=radial(x,t)
            for i,o in enumerate(ops):
                f,g,hx,hy=o[:,1:3]@S
                D=np.array([[f+hx,hy],[hy,f-hx]])
                # Difference of correlators for reversed nucleon spin.
                v=np.array([-M*np.trace(D)/(2*eps),M*np.sum(low*D)/(2*eps),-M**3*np.sum(high*D)/(t*eps)])
                expect=np.array([r[4] if i else 0.,r[5] if i==2 else r[6] if i==3 else 0.,0.])*link
                worst=max(worst,max(abs(v-expect))/max(1,abs(r[0])))
                eig=np.linalg.eigvalsh(source(o,True))
                rows.append([IDS[i],link,x,t,np.min(eig),np.max(eig),int(eig[0]>=-1e-12*np.max(abs(eig)))])
    assert worst<1e-12
    with (OUT/'source_eigenvalues.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['model','link_sign','xN','t','min_eig','max_eig','PSD']);w.writerows(rows)
    angle=np.arctan2(4,3)
    basis=np.array(map_matrix('gluon',Rational(3,5),Rational(4,5),1,route='helicity')[1]).astype(float)
    result={}
    for link in [-1,1]:
        r=direct(.30,.45,MODEL,b,(42,30,32),link=link)
        w=weighted(r,b.flavors);ref=direct(.30,.45,MODEL,b,(42,30,32),angle=angle,link=link)
        rec=(w/c)@basis.T
        result['angle_'+str(link)]=float(np.max(abs(rec-ref.reshape(4,-1))/w[:,:1]))
        assert result['angle_'+str(link)]<1e-9
        n=np.array([l.n for l in labels])
        raw=w/(c*(.45/MA)**n)
        np.testing.assert_allclose(raw*(M/MA)**n*c*(.45/M)**n,w,rtol=1e-14)
        for j,l in enumerate(labels):
            if l.K!=3:continue
            if l.channel=='f':np.testing.assert_allclose(w[1:,j],w[1,j],atol=1e-14);assert abs(w[0,j])<1e-13
            if l.channel=='g':np.testing.assert_allclose(w[:,j],w[0,j],atol=1e-14)
            if l.channel=='h':
                assert max(abs(w[:2,j]))<1e-13
                if l.m>=2 and l.n==l.m+2:assert max(abs(w[:,j]))<1e-13
    result['source_projector_max_scaled_error']=worst
    with open('results/phase2/source_checks.csv') as f:
        checks=[r for r in csv.DictReader(f) if r['source']=='PVGlue24' and 'g1V' not in r['ordinate']]
    for row in checks:
        x=float(row['x']);t=float(row['abscissa'])
        i=['f1Tp','h1','h1Lp','h1Tp'].index(row['ordinate'])
        v=x*(np.sqrt(t)/M)**[1,1,2,3][i]*odd(x,t,96,48)[i]
        np.testing.assert_allclose(v,float(row['calculated']),rtol=1e-12)
    assert len(checks)==40
    with (OUT/'full_vertex_residuals.csv').open('w') as f:
        w=csv.DictWriter(f,checks[0].keys(),lineterminator='\n');w.writeheader();w.writerows(checks)
    result['full_vertex_points_within_tolerance']=sum(r['within_5pct_or_digitization']=='True' for r in checks)
    result['full_vertex_points']=len(checks)
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
if __name__=='__main__':main()
