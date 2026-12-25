import csv,numpy as np
f=lambda x:float(x) if x not in('','null') else np.nan
R=list(csv.DictReader(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'gaia_comparison.csv'))));a={k:np.array([f(r[k]) for r in R]) for k in R[0]}
MG=a['phot_g_mean_mag']+5*np.log10((a['parallax']+.06)/100)-3.076*(a['bp_rp']-2.231);h=a['ipd_gof_harmonic_amplitude'];s=abs(a['bp_rp']-2.231)<.1
print(s.sum(),'bright',np.mean(MG[s]<8.52),'harm',np.mean(h[s]>.614),'both',np.sum((MG[s]<8.52)&(h[s]>.614)))
# distribution for high harmonic
print('of harm>.61, bright frac',np.mean(MG[s&(h>.61)]<8.52),'others',np.mean(MG[s&(h<.3)]<8.52))
V=np.loadtxt(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../../../code/gaia-083726-001811-candidate-triple/vis.csv'),delimiter=',')
for i,n in enumerate('ABC'):
    v=V[V[:,1]==i];t,_,H,p,y=v.T
    X=np.c_[np.sin(H),np.cos(H),t*np.sin(H),t*np.cos(H),p]
    r=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    for m in [2,3,4]:
        Z=np.c_[X,np.sin(m*H),np.cos(m*H)];b=np.linalg.lstsq(Z,y,rcond=None)[0];q=y-Z@b
        print(n,len(v),'m',m,'rms %.3f -> %.3f'%(r.std(),q.std()),'amp %.3f'%np.hypot(*b[-2:]),'F %.1f'%(((r**2).sum()-(q**2).sum())/2/((q**2).sum()/(len(v)-7))))
    Q=np.c_[X,t**2*np.sin(H),t**2*np.cos(H)];b=np.linalg.lstsq(Q,y,rcond=None)[0];q=y-Q@b;print(n,'accel mas/yr2',2*b[-2:],'F %.1f'%(((r**2).sum()-(q**2).sum())/2/((q**2).sum()/(len(v)-7))))
