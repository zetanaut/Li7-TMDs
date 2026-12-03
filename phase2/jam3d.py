"""JAM3D-22 per-member Gaussian TMDs from the pinned public parameter jar."""
import argparse,ast,hashlib,re
from pathlib import Path
import numpy as np
from scipy.special import beta
from .convolution import pauli,direct,weighted
from .production import OUT,MODEL
from nuclear_model.inputs import Q0

class Fit:
    flavors=('u','d')
    swap=[1,0]
    def __init__(self,source):
        file=source/'data/jar-JAM3D_2022.npy'
        if hashlib.sha256(file.read_bytes()).hexdigest()!='034c87f23751d7ea03eab7d189d621efb365721cc0dfa9c7e58c46db330184b9':
            raise ValueError('parameter archive differs from inspected release')
        jar=np.load(file,allow_pickle=True,encoding='latin1').item()
        self.members=len(jar['par']);self.member=0
        data={}
        txt=(source/'data/input-JAM3D_2022.py').read_text()
        for dist,name,fields in re.findall(r"^conf\['params'\]\['(sivers|transversity)'\]\['([^']+)'\]\s*=\s*(\{[^\n]*\})",txt,re.M):
            data[dist,name]=ast.literal_eval(fields)
        fitted={(item[1],item[2]):np.array(jar['par'])[:,i] for i,item in enumerate(jar['order']) if item[0]==1}
        def get(d,n):
            if (d,n) in fitted:return fitted[d,n]
            rec=data[d,n]
            if isinstance(rec['fixed'],str):return get(d,rec['fixed'])
            return np.full(self.members,rec['value'])
        self.params={}
        s=np.log(np.log(Q0**2/.04)/np.log(2./.04))
        for dist in ('transversity','sivers'):
            for fl in self.flavors:
                ps=[get(dist,f'{fl} {c}{i} 1') for i in (0,1) for c in 'Nabcd']
                if np.any(get(dist,f'{fl} N0 2')!=0):raise ValueError('second shape active')
                n,a,b,c,d=(ps[i]+s*ps[i+5] for i in range(5))
                norm=beta(ps[1]+2,ps[2]+1)+ps[3]*beta(ps[1]+3,ps[2]+1)+ps[4]*beta(ps[1]+4,ps[2]+1)
                width=get(dist,'widths1_'+fl+'v')+s*get(dist,'widths2_'+fl+'v')
                self.params[dist,fl]=np.stack((n/norm,a,b,c,d,width),axis=-1)
    def values(self,x,t,dist,fl,member):
        n,a,b,c,d,width=self.params[dist,fl][member]
        col=n*x**a*(1-x)**b*(1+c*x+d*x*x)
        norm=np.exp(-t/width)/(np.pi*width)
        if dist=='sivers':norm*=2*.938**2/width
        return col,col*norm
    def __call__(self,x,z,model,link):
        a=np.zeros((len(x),2,9))
        for j,fl in enumerate(self.flavors):
            a[:,j,3]=self.values(x,abs(z)**2,'transversity',fl,self.member)[1]
            a[:,j,7]=link*self.values(x,abs(z)**2,'sivers',fl,self.member)[1]
        return pauli(a,z/.938,[])

def build(source):
    fit=Fit(source)
    points=[]
    for r in range(fit.members):
        row=[]
        for dist in ('transversity','sivers'):
            for fl in fit.flavors:row.extend(fit.values(.3,.45**2,dist,fl,r))
        points.append(row)
    responses=[]
    for r in range(fit.members):
        fit.member=r
        w=weighted(direct(.3,.45,MODEL,fit,order=(26,16,16)),fit.flavors)
        responses.append(w)
    fit.member=0
    refined=weighted(direct(.3,.45,MODEL,fit,order=(42,30,28)),fit.flavors)
    np.savez_compressed(OUT/'jam3d_components.npz',weighted=responses,member0_refinement=refined,
        nucleon_at_xN_03_k045=points,Q_GeV=Q0,xbar=.3,k=.45,flavors=fit.flavors,link='[+]',
        component_order=['h1_u','h1_d','Sivers_u','Sivers_d'],columns=['collinear_or_first_moment','TMD'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);build(p.parse_args().source)
