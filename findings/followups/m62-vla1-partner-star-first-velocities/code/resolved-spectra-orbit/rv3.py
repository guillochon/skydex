from rv2 import *
def ext3(v,y0,h=3.0):
    d,e,q,wl,_=D[v]; tr0=np.polyval(TR[v],X); 
    # star trace: offset+linear from blocks
    xs=[];cs=[]
    for x in range(440,1000,40):
        yc=int(round(y0+tr0[x]-tr0[700])); p=np.nanmedian(d[yc-3:yc+4,x-20:x+20],1); p=p-p.min(); k=np.argmax(p[1:6])+1; qq=p[k-1:k+2]; xs.append(x);cs.append(yc-3+k+(qq[2]-qq[0])/qq.sum()-(tr0[x]-tr0[700]))
    xs=np.array(xs)-700.;cs=np.array(cs); ok=np.ones(len(xs),bool)
    for _ in range(3): c=np.polyfit(xs[ok],cs[ok],1); r=cs-np.polyval(c,xs); ok=np.abs(r)<max(.1,3*1.48*np.median(np.abs(r[ok])))
    ce=np.polyval(c,X-700.)+tr0-tr0[700]
    f=np.zeros(1024);fe=np.full(1024,1e9); N=np.arange(-12,13)
    # empirical profile by phase for bad-pixel repair: running median of normalized rows
    st=np.array([[np.interp(ce[x]+n,np.arange(1024),d[:,x]) for x in range(1024)] for n in N])
    bad=((q&(4|8|128|256|512|8192))>0)
    dd=d.copy()
    yy=np.round(ce).astype(int)
    for x in range(320,1020):
        rows=np.arange(yy[x]-12,yy[x]+13); g=slice(max(320,x-8),x+9)
        loc=np.array([np.median(d[rr,g]) for rr in rows]); 
        s0=max(np.sum(loc[8:17]),1); sc=np.clip(np.sum(np.where(bad[rows[8:17],x],loc[8:17],d[rows[8:17],x]))/s0,.3,2)
        m=loc*sc; dev=np.abs(d[rows,x]-m)>8*np.sqrt(e[rows,x]**2+(.12*np.abs(m))**2+4)
        k=bad[rows,x]|dev; dd[rows[k],x]=m[k]
        lo_=ce[x]-h;hi_=ce[x]+h; wt=np.clip(np.minimum(rows+.5,hi_)-np.maximum(rows-.5,lo_),0,1)
        bg=np.median(np.sort(loc)[:5]) 
        f[x]=np.sum(wt*(dd[rows,x]-bg)); fe[x]=np.sqrt(np.sum(wt*e[rows,x]**2))
        if (k&(wt>.5)&(np.abs(rows-ce[x])<1.2)).any(): fe[x]*=3
    return wl[320:1020],f[320:1020],fe[320:1020],[c[1]-y0,c[0]*300,0,0]
def rel3(a,mask=None,rng=(4000,5650)):
    y0,h=a
    E_=[ext3(v,y0,h) for v in V]; sp=[norm2(*x[:3]) for x in E_]; vs=np.zeros(len(V))
    for it in range(5):
        r=np.array([fit(*sp[i],tmpl([s for j,s in enumerate(sp) if j!=i],[q for j,q in enumerate(vs) if j!=i]),mask) for i in range(len(V))]); new=r[:,0]-r[:,0].mean()
        if np.max(np.abs(new-vs))<.5: vs=new;break
        vs=new if it<2 else .5*(vs+new)
    m=lambda a:(a>4500)&(a<5600)
    return dict(row=y0,h=h,v=vs,e=r[:,1],c2=r[:,2],flux=np.array([np.median(f[m(a)]) for a,f,e,p in E_]),snr=np.array([np.median(f[m(a)]/e[m(a)]) for a,f,e,p in E_]),p=np.array([x[3] for x in E_]),sp=sp)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    rows=[727,709,891,816,536,769,944,398,731,91,344,616,961,920,206,466,382]
    L=[(y,h) for h in (3.0,2.0) for y in rows]
    with PE(3) as ex: R=list(ex.map(rel3,L,chunksize=1))
    pickle.dump((V,rv.T,R),open('hst/rv3.pkl','wb'))
    for r in R: print(r['row'],r['h'],'%.0f'%r['flux'].mean(),'snr %.0f'%r['snr'].mean(),np.round(r['v']).astype(int),'e %.1f sd %.1f c2 %.2f'%(np.median(r['e']),np.std(r['v'],ddof=1),np.median(r['c2'])))
