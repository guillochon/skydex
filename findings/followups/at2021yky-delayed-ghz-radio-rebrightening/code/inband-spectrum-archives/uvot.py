import glob,numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS
RA,D=16.959277,27.314787
ZP=dict(um2=18.54,uw1=18.95,uw2=19.11)
def ap(d,w,ps,ra,de,r=5.):
    x,y=[float(q) for q in w.all_world2pix(ra,de,0)];yy,xx=np.ogrid[:d.shape[0],:d.shape[1]];R=int(60/ps);x0,y0=int(x),int(y)
    if min(x0,y0)<R or x0+R>=d.shape[1] or y0+R>=d.shape[0]:return None
    s=d[y0-R:y0+R,x0-R:x0+R];yy,xx=np.mgrid[y0-R:y0+R,x0-R:x0+R];q=np.hypot(xx-x,yy-y)*ps;a=q<r;b=(q>20)&(q<55)
    if (s[b]==0).mean()>.97:return None
    bb=s[b];m=bb.mean();c=bb<m+5*np.sqrt(m+.1)+2;bk=bb[c].mean();return s[a].sum()-bk*a.sum(),s[a].sum()+(bk*a.sum())**2/c.sum(),a.sum()
g=pd.read_csv('raw/galex.csv');g.columns=['ra','de','f','ef','n','en'];s=pd.read_csv('raw/sdss2.csv',comment='#')
# optical selection first: blue compact objects; then attach the GALEX measurement
s['ug']=s.u-s.g;s=s[(s.g<21)&(s.r50<2.0)&(((s.type==6)&(s.ug<.6))|((s.type==3)&(s.ug<1.5)))].reset_index(drop=True)
C=[(RA,D,21.01,.107,21.20,3,18.7,1.2,.62)]
for _,y in s.iterrows():
    d=np.hypot((g.ra-y.ra)*.8885,g.de-y.dec)*3600
    if np.hypot((y.ra-RA)*.8885,y.dec-D)*3600<5:continue
    j=d.argmin();
    if d[j]<3 and g.n[j]<21.6 and (d<8).sum()==1:C.append((y.ra,y.dec,g.n[j],g.en[j],g.f[j],y.type,y.mg,y.ug,y.r50))
acc={}
for f in sorted(glob.glob('uvot/*')):
    fl=f.replace('\\','/').split('/')[1][13:16]
    if fl not in('um2','uw1','uw2'):continue
    lt='sw00097' in f
    for h in fits.open(f)[1:]:
        w=WCS(h.header);ps=abs(h.header['CDELT2'])*3600;d=h.data.astype(float)
        for i,c in enumerate(C):
            a=ap(d,w,ps,c[0],c[1])
            if a:
                for key in((i,fl,'late' if lt else 'early'),(i,fl,'all')):
                    z=acc.setdefault(key,[0,0,0]);z[0]+=a[0];z[1]+=a[1];z[2]+=h.header['EXPOSURE']
mg=lambda i,fl,k:(ZP[fl]-2.5*np.log10(acc[(i,fl,k)][0]/acc[(i,fl,k)][2]),1.0857*acc[(i,fl,k)][1]**.5/acc[(i,fl,k)][0]) if (i,fl,k) in acc and acc[(i,fl,k)][0]>0 else (np.nan,np.nan)
out=[]
for i,c in enumerate(C):
    r=dict(i=i,nuv=c[2],enuv=c[3],fuv_nuv=c[4]-c[2] if c[4]>0 else np.nan,typ=c[5],g=c[6],ug=c[7],r50=c[8])
    for fl in ZP:r[fl],r['e'+fl]=mg(i,fl,'all' if i else 'late')
    out.append(r)
o=pd.DataFrame(out);
for fl in ZP:o['d'+fl]=o[fl]-o.nuv
print(o.round(2).to_string());o.to_csv('raw/uv_controls.csv',index=False)
c=o[(o.i>0)&(o.enuv<.2)];rg=np.random.default_rng(1)
for fl in ZP:
    k=c[(c['e'+fl]<.2)];x=k['d'+fl].values;md=np.median(x);sc=1.4826*np.median(abs(x-md));t=o.iloc[0];ex=md-t['d'+fl];bs=np.std([np.median(rg.choice(x,len(x))) for _ in range(2000)]);err=np.sqrt(t['e'+fl]**2+t.enuv**2+max(sc,.1)**2)
    print(fl,'n',len(x),'med %.2f sc %.2f'%(md,sc),'target %.2f'%t['d'+fl],'excess mag %.2f +- %.2f'%(ex,err),'exceed: ',(x<=t['d'+fl]).sum())
