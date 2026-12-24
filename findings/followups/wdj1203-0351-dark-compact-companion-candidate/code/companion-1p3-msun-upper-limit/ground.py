"""Collect ground epochs. Model per survey picked on control-star scatter; errors are control scatter (G 18.5-20)."""
import glob,re;from model import *
USE={'KIDS':'quad6','VIKING_J_57429.29_3497':'aff8','WVST':'cub9','c4d':'aff4'}
def build():
    C=controls();R=[];ctl=[]
    for f in sorted(glob.glob('meas/*.csv')):
        n=f.replace('\\','/').split('/')[1]
        k=[k for k in USE if n.startswith(k)]
        if not k or '_u_' in n:continue
        d=pd.read_csv(f)
        if TID not in d.source_id.values:continue
        e=prep(d);ids=list(e.source_id);o=OPT[USE[k[0]]];T=fitstar(e,ids.index(TID),*o)
        if T is None:print('no fit',n);continue
        Z=[(s,)+tuple(z[:2]) for s in C if s in ids and 18.5<e.G[ids.index(s)]<20 for z in [fitstar(e,ids.index(s),*o)] if z];z=np.array([a[1:] for a in Z])
        if len(z)<6:continue
        sv='VST2013' if k[0]=='WVST' else 'VIKING' if k[0].startswith('VIK') else k[0];R.append((n[:-4],sv,e.t[0],T[0],T[1],max(mad(z[:,0]),4),max(mad(z[:,1]),4),np.median(z[:,0]),np.median(z[:,1]),len(z)))
        ctl+=[(n[:-4],sv,e.t[0],int(s),x,y) for s,x,y in Z]
    p=pd.read_csv('ps1_year.csv')
    for y,q in p.groupby('yr'):
        c=q[(q.star!=TID)&q.G.between(18.5,20)];T=q[q.star==TID].iloc[0];R.append((f'PS1_{y}','PS1',T.t,T.x,T.y,max(mad(c.x),T.s),max(mad(c.y),T.s),c.x.median(),c.y.median(),len(c)));ctl+=[(f'PS1_{y}','PS1',a.t,int(a.star),a.x,a.y) for a in c.itertuples()]
    R=pd.DataFrame(R,columns='img survey t x y ex ey mx my nc'.split()).sort_values('t');R.to_csv('ground.csv',index=False);pd.DataFrame(ctl,columns='img survey t star x y'.split()).to_csv('ground_controls.csv',index=False);return R
if __name__=='__main__':print(build().round(1).to_string())
