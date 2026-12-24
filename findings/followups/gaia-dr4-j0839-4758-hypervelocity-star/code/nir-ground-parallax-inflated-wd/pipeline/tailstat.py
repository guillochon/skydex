import csv,glob,numpy as np
S=[]
for f in glob.glob('fast_*.csv'):
    if open(f,encoding='utf8').read(9)!='source_id':continue
    for r in csv.DictReader(open(f)):
        try:S.append([float(r[k]) for k in('parallax','parallax_error','phot_g_mean_mag','visibility_periods_used','ipd_frac_multi_peak','b','astrometric_excess_noise','bp_rp')]+[int(r['source_id'])])
        except ValueError:pass
A=np.array([s[:8] for s in S]);z=(A[:,0]+.054)/A[:,1]
print('slices',len(glob.glob('fast_*.csv')),'N',len(A))
for n,k in(('all RUWE<1.1',np.ones(len(A),bool)),('vis>=30, multipeak 0',(A[:,3]>=30)&(A[:,4]==0)),('vis>=30, mp0, excess<0.5',(A[:,3]>=30)&(A[:,4]==0)&(A[:,6]<.5)),('same & |b|<10',(A[:,3]>=30)&(A[:,4]==0)&(A[:,6]<.5)&(abs(A[:,5])<10))):
    q=z[k];print(n,k.sum(),'z<0:',(q<0).sum(),'z<-2,-3,-4,-5:',[(q<-t).sum() for t in(2,3,4,5)],'plx<1.6mas&z<2:',((A[k,0]<1.6)&(q<2)).sum(),'min z %.1f'%q.min())
