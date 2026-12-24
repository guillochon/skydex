from phot import *
B={'J':'j','H':'h','Ks':'k'}
def run(f,r=2.0):
    a,w,h,mjd=load(f);ep=2000+(mjd-51544.5)/365.25;band=f.replace('\\','/').split('/')[-1].split('_')[0]
    tf,s,n,x,y,tr=astrom(a,w,ep);px=tf(x,y);
    o=[]
    t2=cKDTree(np.c_[(T['ra']-RA0)*cd*3600,(T['dec']-DE0)*3600])
    ra,de=prop(1999.5)
    ok=(px[:,0]>40)&(px[:,1]>40)&(px[:,0]<a.shape[1]-40)&(px[:,1]<a.shape[0]-40)
    F={}
    for i in np.where(ok)[0]:
        b,sg=bkg(a,*px[i],14,26);q,A=ap(a,*px[i],r);F[i]=(q-b*A,sg*np.sqrt(A))
    z=[]
    b=B[band]
    for i,(q,e) in F.items():
        if not(11.<gm[i]<18.5) or len(tr.query_ball_point((x[i],y[i]),9))>1 or q<=0:continue
        d,j=t2.query(((ra[i]-RA0)*cd*3600,(de[i]-DE0)*3600))
        if d<.4 and T[b+'_cmsig'][j]<.08 and 12.8<T[b+'_m'][j]<15.8 and tc[j]=='000':z.append((T[b+'_m'][j]+2.5*np.log10(q),T[b+'_cmsig'][j]))
    z=np.array(z);zp=np.median(z[:,0]);k=abs(z[:,0]-zp)<.2;zp=np.average(z[k,0],weights=1/(z[k,1]**2+.02**2));ez=z[k,0].std()/k.sum()**.5
    # field-wide empirical noise: blank apertures
    rng=np.random.default_rng(1);bl=[]
    while len(bl)<250:
        X=rng.uniform(40,a.shape[1]-40);Y=rng.uniform(40,a.shape[0]-40)
        if tr.query((X,Y))[0]<9:continue
        bb,_=bkg(a,X,Y,14,26);q,A=ap(a,X,Y,r);bl.append(q-bb*A)
    bl=np.array(bl);sb=1.4826*np.median(abs(bl-np.median(bl)))
    return dict(f=f,band=band,mjd=mjd,zp=zp,ez=ez,nz=int(k.sum()),ast=[float(q*.34) for q in s],n=int(n),blank=float(np.median(bl)),sb=float(sb),flux={int(g['id'][i]):(float(q/10**(.4*zp)*1e9),float(sb/10**(.4*zp)*1e9)) for i,(q,e) in F.items()})
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    fs=sorted(glob.glob('vvv/[JHK]*'))
    with ProcessPoolExecutor(3) as p:R=list(p.map(run,fs))
    json.dump(R,open('ims.json','w'))
    for q in R:
        t=q['flux'][TID];print(q['band'],q['mjd'],'zp %.3f+-%.3f n%d'%(q['zp'],q['ez'],q['nz']),'ast"',['%.3f'%v for v in q['ast']],q['n'],'blank %.2f'%(q['blank']/q['sb']),'nanomgy-Vega %.1f+-%.1f mag %.2f'%(*t,22.5-2.5*np.log10(max(t[0],1e-9))))
