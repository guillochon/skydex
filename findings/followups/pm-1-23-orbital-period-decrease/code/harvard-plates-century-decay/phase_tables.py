"""Phase tables: chi2 against timing shift o (min) for each survey block, fixed template shapes; then joint polynomial fits."""
from lib import *
W=P0*1440; gr=np.arange(0,W,4.); Z=np.load('tpl.npz'); 
def table(d,edges,tpl,ref,free_amp,floor,gcol='g',lab=''):
    """ref(u) is a reference O-C removed first, so each block needs only a constant shift."""
    u=yr(d.t)-2020; t=d.t.to_numpy()-ref(u)/1440; w=1/np.hypot(d.e.to_numpy(),floor); m=d.m.to_numpy(); nh=len(tpl)//2
    D=pd.get_dummies(d[gcol]).to_numpy(float); blk=np.digitize(u+2020,edges)
    # offsets & amplitude from an iterated global solution, then rescale to unit reduced chi2
    amp=1.0; best={b:0. for b in np.unique(blk)}
    T=np.array([X(t-o/1440,P0,nh)@tpl for o in gr])
    for _ in range(6):
        idx=np.array([int(round(best[b]/4))%len(gr) for b in blk]); tt=T[idx,np.arange(len(t))]
        A=np.c_[D,tt] if free_amp else D; y=m if free_amp else m-tt
        c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; off=D@c[:D.shape[1]]; amp=c[-1] if free_amp else 1.
        r=(m-off-amp*T)*w; r2=r**2; best={b:gr[r2[:,blk==b].sum(1).argmin()] for b in best}
    red=min(r2.sum(1)) ; idx=np.array([int(round(best[b]/4))%len(gr) for b in blk]); red=(r2[idx,np.arange(len(t))]).sum()/(len(t)-A.shape[1]-len(best))
    out=[]
    for b in best:
        k=blk==b; c2=r2[:,k].sum(1)/red; out.append(dict(lab=lab,u=u[k].mean(),n=int(k.sum()),chi=c2-c2.min(),ref=float(ref(u[k].mean()))))
    print(lab,'amp %.2f red %.2f'%(amp,red),[(round(o['u']+2020,1),o['n'],round((gr[o['chi'].argmin()]+o['ref'])%W),round(o['chi'][len(gr)//2-len(gr)//2+(o['chi'].argmin()+len(gr)//2)%len(gr)],1)) for o in out]); return out
q=-2.35; ref=lambda u:13*u+q*u**2
a=asas(2); tA=table(a,np.arange(2000.5,2010,1),Z['V'],ref,True,.1,lab='ASAS3 V')
d=load(PF); d=d[d.y<1954]; tD=table(d,[1928,1931,1934,1937,1940,1943,1948],Z['G'],ref,True,.12,lab='Harvard')
p=ps1(); p=p.groupby([(p.t*50).round(),'g']).agg(t=('t','mean'),m=('m','mean'),e=('e','min')).reset_index(level='g'); p=p[p.m>0]; tP=table(p.reset_index(drop=True),[2012.5],Z['G'],ref,True,.03,lab='PS1')
s=pd.read_csv('raw/skym.csv',dtype={'image_id':str}); s=s[s.use_in_clipped==1]; from astropy.time import Time
i=s.image_id; tt=Time([f'{x[:4]}-{x[4:6]}-{x[6:8]}T{x[8:10]}:{x[10:12]}:{x[12:14]}' for x in i]).jd
s=pd.DataFrame(dict(t=bjd(tt),m=s.mag_psf.values,e=.01,g=s['filter'].values)); print(np.round(np.unique(yr(s.t).round(1)),1)); tS=table(s,[2017.],Z['G'],ref,True,.03,lab='SkyMapper')
pickle.dump(dict(A=tA,D=tD,P=tP,S=tS),open('tab.pkl','wb'))
