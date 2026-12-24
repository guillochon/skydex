"""Inject the stack-mean stellar profile at blank positions of every epoch at J/H/Ks = target values, recover with same pipeline."""
from phot import *
import json
from scipy.ndimage import shift
R=json.load(open('ims.json'));MAG={'J':18.47,'H':18.17,'Ks':18.25}
rng=np.random.default_rng(5);P=[]
while len(P)<60:
    dx,dy=rng.uniform(-110,110,2);ra=RA0+dx/3600/cd;de=DE0+dy/3600
    if np.hypot((g['ra']-ra)*cd*3600,(g['dec']-de)*3600).min()>3.5:P.append((ra,de))
P=np.array(P)
def one(q):
    a,w,h,mjd=load(q['f']);ep=2000+(mjd-51544.5)/365.25;tf,s,n,x,y,tr=astrom(a,w,ep);st=[]
    for j in np.where((gm>14.8)&(gm<17.2))[0]:
        if len(tr.query_ball_point((x[j],y[j]),16))>1 :continue
        X,Y=tf(x[j],y[j])[0]
        if not(30<X<a.shape[1]-30 and 30<Y<a.shape[0]-30):continue
        b,_=bkg(a,X,Y,14,24);c=map_coordinates(a-b,np.mgrid[-10:11,-10:11].astype(float)+np.array([Y,X])[:,None,None],order=3);f=ap(a-b,X,Y,2.)[0]
        if f>0:st.append(c/f)
    psf=np.median(st,0);o=[]
    fl=10**(.4*(q['zp']-MAG[q['band']]))
    for ra,de in P:
        X,Y=tf(*w.world_to_pixel_values(ra,de))[0]
        if not(30<X<a.shape[1]-30 and 30<Y<a.shape[0]-30):o.append((np.nan,np.nan));continue
        v=[]
        for on in(0,1):
            c=a[int(Y)-30:int(Y)+31,int(X)-30:int(X)+31].copy();xc,yc=X-int(X)+30,Y-int(Y)+30
            if on:
                gy,gx=np.mgrid[0:61,0:61];c+=fl*map_coordinates(psf,[gy-yc+10,gx-xc+10],order=3,cval=0)
            b,_=bkg(c,xc,yc,14,26);q1,A=ap(c,xc,yc,2.);v.append((q1-b*A)/10**(.4*q['zp'])*1e9)
        o.append(v)
    return q['band'],1/(q['sb']/10**(.4*q['zp'])*1e9)**2,np.array(o),len(st)
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
    with ProcessPoolExecutor(3) as p:O=list(p.map(one,R))
    out={}
    for b in MAG:
        F=np.array([o[2] for o in O if o[0]==b]);W=np.array([o[1] for o in O if o[0]==b])[:,None,None]*np.isfinite(F)
        f=np.nansum(F*W,0)/W.sum(0);t=10**(.4*(22.5-MAG[b]))
        print(b,'in %.1f'%t,'blank mean %.1f sd %.1f'%(np.nanmean(f[:,0]),np.nanstd(f[:,0])),'recovered mean %.1f median %.1f sd %.1f'%(np.nanmean(f[:,1]),np.nanmedian(f[:,1]),np.nanstd(f[:,1])),'blank as bright as target',(f[:,0]>t).sum(),'/',len(f),'psf stars',np.median([o[3] for o in O if o[0]==b]));out[b]=f.tolist()
    json.dump(out,open('inject.json','w'))
