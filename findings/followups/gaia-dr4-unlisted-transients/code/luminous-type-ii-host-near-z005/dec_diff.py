import numpy as np,csv,warnings;warnings.filterwarnings('ignore')
from scipy.ndimage import gaussian_filter,shift
from scipy.optimize import least_squares
O=np.load('dec.npy',allow_pickle=True).item();PS=.263;N=221;c0=N//2;cd=np.cos(np.radians(61.313679))
off=lambda ra,de:((ra-310.407861)*cd*3600,(de+61.313679)*3600)
G=off(310.4124166,-61.3122103);S=off(310.4163286,-61.3108611)
E={k:v for k,v in O.items() if v[4]<.12 and v[5]<1.7}
print('dropped',[k for k in O if k not in E]);yy,xx=np.mgrid[0:N,0:N]
X=-(xx-c0)*PS;Y=(yy-c0)*PS
def cen(s): # register on the bright star next to the galaxy
    cx,cy=c0-S[0]/PS,c0+S[1]/PS;k=np.hypot(xx-cx,yy-cy)<7;w=s[k]-np.percentile(s[k],20);w=np.clip(w,0,None);return (w*xx[k]).sum()/w.sum()-cx,(w*yy[k]).sum()/w.sum()-cy
def aper(D,ox,oy,r=1.25):
    d=np.hypot(X-ox,Y-oy);a=np.clip((r-d)/PS+.5,0,1);b=(d>2.8)&(d<5);return ((D-np.nanmedian(D[b]))*a).sum()
def ee(f,r=1.25): # Moffat beta=3 enclosed flux
    al=f/2/np.sqrt(2**(1/3)-1);return 1-(1+(r/al)**2)**-2
rows=[];keep={}
for b in 'griz':
    L=sorted([(v[1],k,v[5],v[6]) for k,v in E.items() if v[0]==b])
    pre=[l for l in L if l[0]<57300]
    if not pre:
        if not L:continue
        pre=[l for l in L if l[0]>58380];print(b,'no pre-explosion image; reference = 2018 (differences are lower limits)')
    ft=max(max(l[2] for l in L),1.25)*1.02
    def conv(l):
        dx,dy=cen(l[3]);s=shift(np.nan_to_num(l[3]),(-dy,-dx),order=3);return gaussian_filter(s,np.sqrt(max(ft**2-l[2]**2,.01))/2.355/PS)
    im={l[1]:conv(l) for l in L}
    rad=np.hypot(*G);ctl=[]
    for f in(.8,1.,1.2):
        for a in np.arange(0,360,20):
            x,y=G[0]+f*rad*np.cos(np.radians(a)),G[1]+f*rad*np.sin(np.radians(a))
            if np.hypot(x,y)>4 and np.hypot(x-S[0],y-S[1])>5:ctl.append((x,y))
    for l in L:
        P=[p for p in pre if p[1]!=l[1]]
        if not P:continue
        ref=np.mean([im[p[1]] for p in P],0)
        # scale using the galaxy+star light
        k=(np.hypot(X-G[0],Y-G[1])<9)&(np.hypot(X,Y)>3);A=np.c_[ref[k],np.ones(k.sum())];q=np.linalg.lstsq(A,im[l[1]][k],rcond=None)[0];D=im[l[1]]-q[0]*ref-q[1];D/=q[0]
        f=aper(D,0,0)/ee(ft);c=np.array([aper(D,*z) for z in ctl])/ee(ft);sd=1.48*np.median(abs(c-np.median(c)))
        rows.append((b,l[0],l[1],f*3.631,sd*3.631,np.median(c)*3.631,q[0],l in pre));keep[l[1]]=(b,l[0],D)
        m=22.5-2.5*np.log10(f) if f>2*sd else np.nan
        print(f"{b} {l[0]:.1f} {2000+(l[0]-51544.5)/365.25:.2f} {'PRE' if l in pre else 'post'} f={f*3.631:6.2f}+-{sd*3.631:.2f} uJy (ring {np.median(c)*3.631:5.2f}) mag {m:.2f} lim3 {22.5-2.5*np.log10(3*sd):.1f} scale {q[0]:.3f} ft {ft:.2f}")
csv.writer(open('dec_diff.csv','w',newline='')).writerows([('band','mjd','file','flux_ujy','err_ujy','ring_median_ujy','scale','pre')]+rows);np.save('dec_D.npy',keep,allow_pickle=True)
