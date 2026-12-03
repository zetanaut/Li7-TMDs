"""Digitize only the dark replica-11 curves inside the six panels of the journal Fig. 3."""
import argparse,csv
import fitz
import numpy as np
from .model import radial,M
from .checks import OUT
def run(pdf):
    page=fitz.open(pdf)[7]
    scale=5
    pix=page.get_pixmap(matrix=fitz.Matrix(scale,scale))
    img=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,3).astype(float)
    # Calibrations from frame and tick positions on a 1.3x rendering of page 8.
    rows=[]
    for j,(y0,ymax,top) in enumerate([(265.2,8.,98.5),(506.3,.2,343.6),(746.9,.4,584.3)]):
        for x,x0,x1 in ([(.001,136,361),(.1,430.4,655.7)] if j==0 else
                        [(.001,140.6,361.2),(.1,429.7,649.8)]):
            for t in [.09,.15,.27,.39,.55]:
                col=round((x0+t*(x1-x0))/1.3*scale)
                # Exclude axes and legend in the upper right corner.
                lo=int((top+.30*(y0-top) if t>.30 else top+2)*scale/1.3)
                hi=int((y0-.45)*scale/1.3)
                strip=img[lo:hi,col]
                mask=(strip.max(axis=1)<165)&(np.ptp(strip,axis=1)<24)
                y=np.where(mask)[0]
                if len(y)==0:raise ValueError((j,x,t,'no curve pixels'))
                yy=(np.median(y)+lo+.5)*1.3/scale
                observed=(y0-yy)*ymax/(y0-top)
                uncertainty=.8*1.3*ymax/(y0-top)
                v=radial(x,t,96)
                prediction=x*(v[0] if j==0 else np.sqrt(t)/M*v[[0,4,6][j]])
                alt=x*np.sqrt(t)/M*v[5] if j==2 else ''
                rows.append([x,t,['xf','x_p_over_M_FS','x_p_over_M_h1'][j],observed,uncertainty,prediction,alt,
                             abs(prediction-observed)<=uncertainty+.05*abs(observed)])
    with (OUT/'journal_fig3.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['xN','t','ordinate','journal','vertical_allowance','tree_or_table','Eq42','within_5pct_plus_graphical']);w.writerows(rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('journal');run(p.parse_args().journal)
