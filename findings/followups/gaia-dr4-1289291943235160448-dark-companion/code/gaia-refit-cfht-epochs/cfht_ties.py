"""Final CFHT epochs. The distortion terms are the mean of the three images; the tie is chosen by the scatter of the control stars, not by the target."""
import sys;import tracks as T,numpy as np,pandas as pd
from rad import solve,CEN
import rad
def load(o):
    cen=((CEN[o][0]-T.RA0)*T.cd*60,(CEN[o][1]-T.DE0)*60);e=T.prep2(pd.read_csv(f'cfht_stars_{o}.csv'),16.5);j=e.index[e.source_id==T.TID][0];return e,cen,j,[i for i in e.index if e.ruwe[i]<1.2 and 16.5<e.G[i]<19.2 and i!=j]
O=('2610276','2610485','2771840');L={o:load(o) for o in O}
K=np.array([solve(L[o][0],L[o][2],L[o][1],k=2,scl=20)[3] for o in O]);km=K.mean(0);print('distortion',K.round(1).tolist(),'mean',km.round(2))
def fixed(e,cen):
    Xc,Yc=(e.X-cen[0])/60,(e.Y-cen[1])/60;R=Xc**2+Yc**2;f=1e3*(km[0]*R+km[1]*R*R);return e.assign(dx=e.dx-f*Xc,dy=e.dy-f*Yc)
V=[dict(quad=q,col=c,scl=s,rad=r) for q in(0,1) for c in(0,1) for s,r in((3,9),(5,14),(20,14))];res={}
for i,kw in enumerate(V):
    for o in O:
        e,cen,j,C=L[o];e=fixed(e,cen);z,n,_,_=solve(e,j,(0,0),k=0,**kw);c=np.array([solve(e,q,(0,0),k=0,**kw)[0] for q in C]);sd=np.sqrt(np.mean(np.clip(c-np.median(c,0),-25,25)**2,0));mad=1.48*np.median(abs(c-np.median(c,0)),0);res[i,o]=(z,np.median(c,0),mad,sd,n,c,e.source_id[C].values)
score=[np.sqrt(np.mean([(res[i,o][2]**2).mean() for o in O])) for i in range(len(V))];score2=[np.sqrt(np.mean([(res[i,o][3]**2).mean() for o in O])) for i in range(len(V))]
for i in np.argsort(score):print(V[i],'mad %.1f rms %.1f'%(score[i],score2[i]),' | '.join('%.1f %.1f'%tuple(res[i,o][0]) for o in O))
b=int(np.argmin(np.array(score)+np.array(score2)));print('chosen',V[b]);out=[];ctr=[]
for o in O:
    z,md,mad,sd,n,c,ids=res[b,o];t=pd.read_csv(f'cfht_stars_{o}.csv').t[0];out.append((o,t,*z,*np.maximum(mad,0.),*sd,*md,n,len(c)));ctr+=[(o,s,*v) for s,v in zip(ids,c)]
pd.DataFrame(out,columns='image t x y ex_mad ey_mad ex_rms ey_rms mx my nref ncontrol'.split()).round(4).to_csv('cfht_target.csv',index=False);pd.DataFrame(ctr,columns='image source_id x y'.split()).round(2).to_csv('cfht_controls.csv',index=False);print(open('cfht_target.csv').read())
P=pd.DataFrame(ctr,columns='o s x y'.split()).pivot(index='s',columns='o',values='y');print('control N correlation\n',P.where(abs(P)<25).corr().round(2));m=P.mean(axis=1);print('control mean N offset over the 3 images: n',P.notna().all(axis=1).sum(),'mad',round(1.48*(m[P.notna().all(axis=1)]).abs().median(),2),sorted(m[P.notna().all(axis=1)].round(1)))
