"""Swift XRT: events near the star, energies, centroid, chance rate from random apertures on the summed events"""
import numpy as np,glob
from astropy.io import fits;from astropy.wcs import WCS;from scipy.stats import poisson;from astropy.time import Time
ra,de=183.49266,-44.25691;A=[];ex=[]
for f in sorted(glob.glob('swift/*po_cl.evt.gz')):
    H=fits.open(f);d=H[1].data;h=H[1].header;tl=int([k for k in h if k.startswith('TTYPE') and h[k]=='X'][0][5:]);w=WCS(naxis=2);w.wcs.ctype=['RA---TAN','DEC--TAN'];w.wcs.crpix=[h[f'TCRPX{tl}'],h[f'TCRPX{tl+1}']];w.wcs.crval=[h[f'TCRVL{tl}'],h[f'TCRVL{tl+1}']];w.wcs.cdelt=[h[f'TCDLT{tl}'],h[f'TCDLT{tl+1}']]
    r=w.all_pix2world(np.column_stack([d['X'],d['Y']]),1);m=(d['PI']>=30)&(d['PI']<=1000)&(d['GRADE']<=12);A.append(np.column_stack([r,d['PI']/100,d['TIME'],np.full(len(d),len(A))])[m])
    e=fits.open('swift/'+f.replace('\\','/').split('/')[1][:13]+'xpc_ex.img.gz')[0];ex.append((e.data.astype(float),WCS(e.header)))
A=np.vstack(A);dx=(A[:,0]-ra)*np.cos(np.radians(de))*3600;dy=(A[:,1]-de)*3600;r=np.hypot(dx,dy)
print('events',len(A));i=np.argsort(r)[:14]
for k in i:
    mj=51910.0007428703703703+A[k,3]/86400;print('r %.1f" dx %.1f dy %.1f E %.2f keV obs %d MJD %.4f phase~%.2f'%(r[k],dx[k],dy[k],A[k,2],A[k,4],mj,((mj-60000.09856)/.242309521)%1))
E=lambda a,b:sum(float(q[0][int(round(p[1])),int(round(p[0]))]) if 0<=p[0]<999 and 0<=p[1]<999 else 0 for q in ex for p in [q[1].all_world2pix([[a,b]],0)[0]])
rng=np.random.default_rng(2);T0=E(ra,de)
for R in(10,15,20,23.6,30):
    n=(r<R).sum();b=((r>60)&(r<200)).sum()*R**2/(200**2-60**2);c=[]
    for _ in range(3000):
        q=rng.uniform(-420,420,2)
        a,bb=ra+q[0]/3600/np.cos(np.radians(de)),de+q[1]/3600
        if np.hypot(*q)<60 or E(a,bb)<.7*T0:continue
        c.append((np.hypot(dx-q[0],dy-q[1])<R).sum())
    c=np.array(c);print('R %.0f": N %d, expected %.2f, Poisson p %.1e; random positions %d, with >=N %.4f, mean %.2f'%(R,n,b,poisson.sf(n-1,b),len(c),(c>=n).mean(),c.mean()))
k=r<23.6;print('centroid %.1f+-%.1f, %.1f+-%.1f'%(dx[k].mean(),dx[k].std()/np.sqrt(k.sum()),dy[k].mean(),dy[k].std()/np.sqrt(k.sum())),'exposure',T0)
import pandas as pd;F=pd.read_csv('gaia/field.csv');F['s']=np.hypot((F.ra-ra)*np.cos(np.radians(de)),F.dec-de)*3600;print(F[F.s<30].sort_values('s')[['s','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax']].to_string())
