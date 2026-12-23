import pickle,glob,numpy as np,pandas as pd
from scipy.ndimage import maximum_filter
P={'A':(150.323067,2.449178),'B':(150.323035,2.448953)}
def apf(im,x,y,r,s=7):
    x0,y0=int(x)-9,int(y)-9;sub=im[y0:y0+19,x0:x0+19];Y,X=np.mgrid[y0:y0+19,x0:x0+19];o=(np.arange(s)+.5)/s-.5
    m=sum((np.hypot(X+a-x,Y+b-y)<r) for a in o for b in o)/s**2;return np.nansum(sub*m),m.sum()
D=[pickle.load(open(f,'rb')) for f in sorted(glob.glob('rom/*.pkl'))];R=[]
from collections import defaultdict
ee=defaultdict(list)
for o in D:
    f=o['name'][-4:];im=o['data'].astype(float)*o['conv']*o['area']*1e15;im[(o['dq']&(1|1024|2048|4))>0]=np.nan;im-=np.nanmedian(im);o['im']=im
    t=np.nan_to_num(im);pk=(t==maximum_filter(t,25))&(t>400)&(t<60000)
    for y,x in zip(*np.where(pk)):
        if 15<x<im.shape[1]-15 and 15<y<im.shape[0]-15 and np.isfinite(im[y-9:y+10,x-9:x+10]).all():
            s=slice(y-2,y+3),slice(x-2,x+3);d=np.clip(im[s],0,None);yy,xx=np.mgrid[y-2:y+3,x-2:x+3];cx,cy=(d*xx).sum()/d.sum(),(d*yy).sum()/d.sum()
            a,b=apf(im,cx,cy,.2/.11)[0],apf(im,cx,cy,8)[0];an=[apf(im,cx,cy,5)[0]]
            if b>0: ee[f].append((a/b,an[0]/b,b))
C={}
for f,v in ee.items():
    v=np.array(v);q=v[(v[:,1]>.85)&(v[:,1]<1.08)&(v[:,2]>2500)];top=np.sort(q[:,0])[-max(6,len(q)//3):];C[f]=np.median(top);print(f,len(v),len(q),'EE0.2/0.88 stellar locus',np.median(top).round(3),top.round(2)[-8:])
rng=np.random.default_rng(0)
for o in D:
    f=o['name'][-4:];im=o['im'];bl=[]
    for _ in range(400):
        x,y=o['x']-o['x0']+rng.uniform(-150,150),o['y']-o['y0']+rng.uniform(-150,150)
        if 12<x<im.shape[1]-12 and 12<y<im.shape[0]-12: bl.append(apf(im,x,y,.2/.11,3)[0])
    s=1.4826*np.median(abs(np.array(bl)-np.median(bl)))
    for k,(r,d) in P.items():
        q=np.hypot((o['ra']-r)*np.cos(np.radians(d)),o['dec']-d);j=np.unravel_index(q.argmin(),q.shape)
        # subpixel: local linear solve
        J=np.array([[ (o['ra'][j[0],j[1]+1]-o['ra'][j]),(o['ra'][j[0]+1,j[1]]-o['ra'][j])],[(o['dec'][j[0],j[1]+1]-o['dec'][j]),(o['dec'][j[0]+1,j[1]]-o['dec'][j])]]);dx,dy=np.linalg.solve(J,[r-o['ra'][j],d-o['dec'][j]])
        v=apf(im,j[1]+dx,j[0]+dy,.2/.11)[0]-np.median(bl);R.append((k,f,o['start'][:10],v/C[f],s/C[f],o['name']))
R=pd.DataFrame(R,columns='comp filt date flux err name'.split());R.to_csv('roman_mine.csv',index=False)
g=R.groupby(['comp','filt','date']).apply(lambda t:pd.Series(dict(n=len(t),f=np.average(t.flux,weights=t.err**-2),e=(t.err**-2).sum()**-.5,sd=t.flux.std()/len(t)**.5)),include_groups=False);print(g.round(0))
