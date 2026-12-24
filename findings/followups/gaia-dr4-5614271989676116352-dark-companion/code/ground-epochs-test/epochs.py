"""Epoch means for the target and every control star. Errors = robust scatter of the controls after identical averaging."""
from tie import *
A=pd.concat([pd.read_csv('tied_images.csv',dtype={'img':str}),pd.read_csv('tied_ps1.csv',dtype={'img':str})],ignore_index=True);A['band']=A.band.fillna('stack').astype(str)
mad=lambda v:1.48*np.nanmedian(abs(v-np.nanmedian(v)))
def grp(r):
    if r.sv=='ps1':return 'ps1_%d'%np.floor(r.t+.4)
    if r.sv=='vvvx':return 'vvvx_'+('2018' if r.t<2018.5 else '2019') if (r.band=='stack' or r.t<2018.5) and r.fwhm<1. else ''
    if r.band.startswith('u_'):return ''
    return r.sv+'_%.1f'%r.t
im=A.groupby('img').first().reset_index();im['grp']=[grp(r) for r in im.itertuples()];A=A.merge(im[['img','grp']],on='img');A=A[A.grp!='']
c=A[A.star!=TID];w=c.groupby('img').agg(sx=('x',mad),sy=('y',mad),mx=('x','median'),my=('y','median'),nc=('x','size'));A=A.join(w,on='img');A=A[A.nc>=20]
out=[]
for (gr,st),q in A.groupby(['grp','star']):
    N=A[A.grp==gr].img.nunique()
    if len(q)<max(1,.6*N):continue
    r=[gr,st,len(q),(q.t/q.sx**2).sum()/(1/q.sx**2).sum()]
    for a in 'xy':
        v=q[a]-q['m'+a];W=1/np.hypot(q['s'+a],3)**2;m=np.ones(len(q),bool)
        if len(q)>=4:m=(abs(v-np.median(v))<4*np.hypot(q['s'+a],3)).values
        r.append((v*W)[m].sum()/W[m].sum())
    out.append(r)
S=pd.DataFrame(out,columns='grp star n t x y'.split());S.to_csv('epochs.csv',index=False);C=S[S.star!=TID];T=S[S.star==TID].set_index('grp')
q=C.groupby('grp').agg(nc=('x','size'),ex=('x',mad),ey=('y',mad),mx=('x','median'),my=('y','median'))
o=T[['t','n','x','y']].join(q).sort_values('t');o.x-=o.mx;o.y-=o.my;o.to_csv('target_epochs.csv');print(o.round(2).to_string())
for a in'xy':
    P=C.pivot_table(index='star',columns='grp',values=a);P=P.where(abs(P-P.median())<4*P.apply(mad));print(a);print(P[o.index].corr(min_periods=30).round(2).to_string())
