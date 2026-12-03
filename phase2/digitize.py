"""Read vector paths in the authors' figures. Requires PyMuPDF."""
import argparse,csv,re
from pathlib import Path
import fitz
import numpy as np

def points(d):
    return np.array([list(d['items'][0][1])]+[list(i[-1]) for i in d['items']])

def extract(src):
    rows=[]
    def add(model,fl,name,x,path,x0,dx,y0,dy,ts):
        a=points(path)
        for t in ts:
            y=np.interp(x0+dx*t,a[:,0],a[:,1])
            rows.append([model,fl,name,x,t,(y-y0)/dy,0.5/abs(dy)])
    p=fitz.open(src/'bcr.pdf')[19]
    d=p.get_drawings()
    for fl,c,h,x0,dx,z,dy,hy,hdy in [('u',210,3,98.4277,191.9473,518.294,-1984,266.5,-398),
                                      ('d',326,114,343.504,197.791,618.833,-2033,197.,-591)]:
        add('BCR08',fl,'xf1Tperp_first_moment','varies',d[c],x0,dx,z,dy,[.1,.2,.3,.4,.5,.7])
        hx0=d[h]['rect'].x0
        add('BCR08',fl,'xh1_vs_k',.1,d[h],hx0,d[h]['rect'].width,hy,hdy,[.1,.2,.35,.5,.7])
    p=fitz.open(src/'2005.02288/fig4.pdf')[0]
    curves=[d for d in p.get_drawings() if d['color']==(0,0,0) and len(d['items'])>150]
    for i,d in enumerate(curves):
        j=i//2
        add('PVGlue20','g',['xf1','xg1L','xg1T','xh1perp'][j],[.1,.001][i%2],d,
            d['rect'].x0,d['rect'].width,[155.219,155.219,312.991,313.212,337.266,336.586,632.491,632.586][i],
            [-26.45,-1266,-112.5,-.2805][j],[.04,.10,.20,.40,.70])
    for j,code in enumerate(('f1Tp','h1','h1Lp','h1Tp','f1Tp_g1V')):
        for exp in (1,3):
            base,_,variant=code.partition('_')
            suffix='_'+variant if variant else ''
            p=fitz.open(src/f'2402.17556/TMD_x{base}_gg_x-1d-{exp}{suffix}.pdf')[0]
            drawings=p.get_drawings()
            d=next(d for d in drawings if d['color']==(0,0,0) and len(d['items'])>24)
            words=p.get_text('words')
            xt=sorted(set(round(d['rect'].x0,3) for d in drawings if d['rect'].width==0 and d['rect'].height>300))
            yt=sorted(set(round(d['rect'].y0,3) for d in drawings if d['rect'].width>420 and d['rect'].height==0))
            ticks=[]
            for w in words:
                if w[2]>xt[0]-4:continue
                try: num=float(w[4].replace('−','-'))
                except ValueError: continue
                center=(w[1]+w[3])/2
                nearest=min(yt,key=lambda v:abs(v-center))
                if abs(nearest-center)<4:ticks.append((num,nearest))
            slope,intercept=np.polyfit(*np.transpose(ticks),1)
            add('PVGlue24','g',code,10.**-exp,d,d['rect'].x0,d['rect'].width,intercept,slope,[.04,.10,.20,.40,.70])
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('sources',type=Path);args=p.parse_args()
    with open('results/phase2/source_figure_points.csv','w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(('source','flavor','ordinate','x','abscissa','published','half_point_y'));w.writerows(extract(args.sources))
