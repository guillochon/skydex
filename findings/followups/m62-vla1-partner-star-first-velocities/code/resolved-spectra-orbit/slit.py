import json,numpy as np
from astropy.io import fits
d=json.load(open('hst/hsc.json'));n=[i['name'] for i in d['info']];A=np.array(d['data'],dtype=object)
g=lambda k:np.array([np.nan if (v is None or v==-999) else float(v) for v in A[:,n.index(k)]])
ra,de,b,r=g('MatchRA'),g('MatchDec'),g('A_F435W'),g('A_F625W'); v=g('W2_F555W'); ha=g('A_F658N');uu=g('W3_F390W')
ids=g('MatchID'); i=np.where(ids==62953965)[0][0]
print('target',ra[i],de[i],'B',b[i],'V',v[i],'R',r[i],'Ha',ha[i],'390',uu[i])
r0,d0=ra[i],de[i]
dx=(ra-r0)*np.cos(np.radians(d0))*3600; dy=(de-d0)*3600
dd=np.hypot(dx,dy); 
for j in np.argsort(dd)[:14]: print(int(ids[j]),dx[j].round(2),dy[j].round(2),b[j],v[j],r[j],uu[j])
# mean flux proxy ~ V band: use mean of B,R
m=np.where(np.isfinite(b)&np.isfinite(r),0.5*b+0.5*r,np.where(np.isfinite(v),v,np.nan))
def prof(pa,off,ny=1024,yt=0.,w=0.1,scale=0.05078):
    p=np.radians(pa); al=dx*np.sin(p)+dy*np.cos(p); ac=dx*np.cos(p)-dy*np.sin(p)
    from scipy.special import erf
    s=0.045; ac=ac-off
    fr=0.5*(erf((w/2-ac)/s/1.414)-erf((-w/2-ac)/s/1.414))
    f=np.where(np.isfinite(m),10**(-0.4*(m-18.5)),0)*fr
    y=np.arange(-1000,1000); P=np.zeros(2000)
    k=(f>1e-3)
    for a,ff in zip(al[k],f[k]): P+=ff*np.exp(-0.5*((y-a/scale)/1.0)**2)
    return P
if __name__=='__main__':
    for V in ['01010','03010','04010','05010','07010','12010']:
        c=fits.open(f'hst/ocui{V}_crj.fits')[1].data; pr=np.median(c[:,600:900],axis=1); pr=np.clip(pr-np.percentile(pr,20),0,None)
        best=[]
        for sg in(0,180):
          for off in np.arange(-.3,.31,.05):
            P=prof(34.65+sg,off)
            for y0 in range(860,945):
                q=P[1000-y0:2024-y0]; cc=np.corrcoef(np.sqrt(q),np.sqrt(pr))[0,1]; best.append((cc,sg,round(off,2),y0))
        best.sort(reverse=True); print(V,best[:3])
