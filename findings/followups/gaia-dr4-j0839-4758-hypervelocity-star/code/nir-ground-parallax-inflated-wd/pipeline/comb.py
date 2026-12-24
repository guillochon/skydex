import json,numpy as np,csv
from phot import g,gm,TID,DE0
R=json.load(open('ims.json'));ids=g['id'];idx={int(s):i for i,s in enumerate(ids)}
M={}
for b in('J','H','Ks'):
    F=np.full((len(ids),40),np.nan);E=F.copy();n=0
    for q in R:
        if q['band']!=b:continue
        for s,(f,e) in q['flux'].items():F[idx[int(s)],n]=f;E[idx[int(s)],n]=e
        n+=1
    W=1/E**2;f=np.nansum(F*W,1)/np.nansum(W,1);e=np.nansum(W,1)**-.5
    n1=np.isfinite(F).sum(1);c=np.nansum((F-f[:,None])**2*W,1)
    M[b]=(f,e,n1,c)
i=idx[TID]
from scipy.spatial import cKDTree
xy=np.c_[(g['ra']-129.96091)*np.cos(np.radians(DE0))*3600,(g['dec']+47.974965)*3600]
nn=cKDTree(xy).query(xy,k=2)[0][:,1]
bprp=g['phot_bp_mean_mag']-g['phot_rp_mean_mag']
mag={b:22.5-2.5*np.log10(np.where(M[b][0]>0,M[b][0],np.nan)) for b in M};er={b:1.0857*M[b][1]/M[b][0] for b in M}
if __name__=='__main__':
    for b in M:
        f,e,n1,c=M[b];print(b,'target flux %.1f+-%.1f S/N %.1f mag %.3f+-%.3f n%d chi2 %.1f'%(f[i],e[i],f[i]/e[i],mag[b][i],er[b][i],n1[i],c[i]))
        # blue: even/odd
        k=(gm>19.6)&(gm<20.4)&(nn>3)&(n1>=n1[i]*.6)&(np.arange(len(gm))!=i);print('   comparison chi2/n for faint stars',np.nanmedian(c[k]/(n1[k]-1)),k.sum())
    for lo,hi,bl,bh in((19.,20.6,1.48,1.74),(16.5,20.6,1.52,1.70),(15,18.5,1.52,1.70)):
        k=(gm>lo)&(gm<hi)&(bprp>bl)&(bprp<bh)&(nn>3)&(np.arange(len(gm))!=i)
        print('field G',lo,hi,'bprp',bl,bh,'n',k.sum())
        for n,v in dict(GJ=gm-mag['J'],GK=gm-mag['Ks'],JH=mag['J']-mag['H'],JK=mag['J']-mag['Ks'],HK=mag['H']-mag['Ks']).items():
            z=v[k&np.isfinite(v)];p=np.percentile(z,[0,2.5,16,50,84,97.5]);print('  ',n,'target %.2f'%v[i],'field pct',np.round(p,2),'rank %.3f of %d'%((z<v[i]).mean(),len(z)))
