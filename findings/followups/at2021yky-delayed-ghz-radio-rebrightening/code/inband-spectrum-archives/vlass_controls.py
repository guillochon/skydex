from vlass import *
from astropy.table import Table;import json
def O(f):
    h=[x for x in fits.open(f) if x.data is not None][0];hd=h.header;return dict(d=np.squeeze(h.data).astype(np.float32),w=WCS(hd).celestial,px=abs(hd['CDELT2'])*3600,b=(hd['BMAJ']*3600,hd['BMIN']*3600,hd['BPA']))
a,b=O('raw/vb/tt0.fits'),O('raw/vb/tt1.fits');d=np.where(np.isfinite(a['d']),a['d'],-1);print(d.shape)
pk=(maximum_filter(d,25)==d)&(d>1.8e-3);ys,xs=np.where(pk);ra,de=a['w'].all_pix2world(xs,ys,0);o=[]
Lm=[(n,Table.read(f'raw/{t}.ecsv',format='ascii.ecsv')) for n,t in(('low',"racs_low2_v02"),('mid','racs_mid_components_v01'))]
def near(t,r,q,rad):
    s=np.hypot((np.array(t['ra'],float)-r)*.8885,np.array(t['dec'],float)-q)*3600;i=np.where(s<rad)[0];return i,s
f=forced
for r,q in zip(ra,de):
    c=fit(a,r,q)
    if c is None or not 2<c['A']:continue
    fr=fit(a,r,q,True);R=(r+c['x']/3600/.8885,q+c['y']/3600);t1=forced(b,*R);t0=forced(a,*R);s=np.hypot((r-ra)*.8885,q-de)*3600;iso=(s<30).sum()==1
    e=dict(ra=R[0],dec=R[1],A=c['A'],IA=fr['I']/c['A'],alpha=t1/t0,iso=bool(iso),sep=float(np.hypot((r-P[0])*.8885,q-P[1])*60))
    for n,t in Lm:
        i,s=near(t,*R,40)
        if len(i)==1 and s[i[0]]<4:e[n]=float(t['total_flux'][i[0]])
    o.append(e)
json.dump(o,open('raw/vctl.json','w'))
G=[e for e in o if e['iso'] and e['IA']<1.25 and e['sep']>.3];print('all',len(o),'iso compact',len(G))
for e in G:
    lm=np.log(e['A']*e['IA']/e['mid'])/np.log(3/1.3675) if 'mid' in e else np.nan;print('%.3f %.3f A %.1f I/A %.2f in-band %.2f  mid-VLASS %.2f sep %.0f'%(e['ra'],e['dec'],e['A'],e['IA'],e['alpha'],lm,e['sep']));e['lm']=lm
x=np.array([(e['alpha'],e['lm'],e['A']) for e in G if np.isfinite(e['lm'])]);dl=x[:,0]-x[:,1];print('diff med %.2f mad %.2f n %d'%(np.median(dl),1.4826*np.median(abs(dl-np.median(dl))),len(dl)));w=x[:,2]>4;print('A>4',np.median(dl[w]),1.4826*np.median(abs(dl[w]-np.median(dl[w]))),w.sum());A=np.array([e['alpha'] for e in G if e['A']>3.5]);print('alpha max',np.sort(A)[::-1][:6],len(A))
