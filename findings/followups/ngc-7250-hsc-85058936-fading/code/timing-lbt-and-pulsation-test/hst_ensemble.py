import pickle,numpy as np
from astropy.table import Table
rows,F,CS,ctls=pickle.load(open('psf.pkl','rb')); ap=Table.read('hst_phot.csv'); z=np.load('cmp.npz')
vis=[r[0] for r in rows]; filt=np.array([r[3] for r in rows]); mjd=np.array([r[2] for r in rows]); out=[]
G=np.array([z[v] for v in vis]); K=np.array([ap['apc'][list(ap['visit']).index(v)] for v in vis])
raw=G/K[:,None]  # r=3px aperture in nJy
EE={'F350LP':.79,'F555W':.80,'F814W':.725,'F814W_ACS':.80}
tap=np.array([ap['flux'][list(ap['visit']).index(v)] for v in vis])/K; tm=np.array([ap['ctlmed'][list(ap['visit']).index(v)] for v in vis])/K; te=np.array([ap['err'][list(ap['visit']).index(v)] for v in vis])/K
for f in ['F350LP','F555W','F814W']:
  i=np.nonzero(filt==f)[0]; A=raw[i]; md=np.nanmedian(A,0); b=np.isfinite(A).all(0)&(md>700)&(md<30000); 
  s=np.array([np.median(A[j][b]/md[b]) for j in range(len(i))]); B=A/s[:,None]/EE[f]
  # faint comparison stars near target brightness
  m2=np.nanmedian(B,0); ft=np.isfinite(A).all(0)&(m2>120)&(m2<900); rms=1.48*np.nanmedian(abs(B[:,ft]/m2[ft]-1),0)
  T=(tap-tm)[i]/s/EE[f]; e=te[i]/s/EE[f]
  chi=((B-m2)**2/e[:,None]**2).sum(0)[ft]/(len(i)-1)
  print(f,'ncal',b.sum(),'scales',s.round(3),'faint comps',ft.sum(),'med frac rms',np.median(rms).round(3),'red chi2 comps 50/90/max',np.percentile(chi,[50,90,100]).round(2))
  mt=np.average(T,weights=1/e**2); print('   target chi2_red',(((T-mt)/e)**2).sum()/(len(i)-1))
  for j,a in enumerate(i): out.append((vis[a],rows[a][1],round(mjd[a],3),f,round(T[j],1),round(e[j],1),rows[a][5],rows[a][6])); print('   ',*out[-1])
for a in np.nonzero(filt=='F814W_ACS')[0]: out.append((vis[a],rows[a][1],round(mjd[a],3),'F814W_ACS',round((tap-tm)[a]/.8,1),round(te[a]/.8,1),rows[a][5],rows[a][6])); print(*out[-1])
Table(rows=out,names='visit date mjd filt ap_njy ap_err psf_njy psf_err'.split()).write('lc.csv',overwrite=True)
