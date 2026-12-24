"""Independent least-squares refit of the DR4 epoch astrometry, bootstrap errors, and radial-velocity ephemeris."""
import numpy as np,json
import csv
csv.field_size_limit(10**8)
arr=lambda s:np.array([float(x) if x.strip() not in('','null') else np.nan for x in s.strip('()').split(',')])
def load(f,flag=True):
    out=[]
    for r in csv.DictReader(open(f)):
        w,e,t,th=(arr(r[k]) for k in('centroid_pos_al','centroid_pos_error_al','obs_time_tcb','scan_pos_angle'))
        try: bc=float(r['obs_time_bary_corr']);pf=float(r['parallax_factor_al'])
        except ValueError: continue
        u=np.array([x.strip()=='true' for x in r['used_by_agis_al'].strip('()').split(',')])
        if not(len(w)==len(e)==len(th)==len(u)) : continue
        cf=arr(r['colour_factor_al'])
        cf=cf if len(cf)==len(w) else np.full(len(w),np.nan)
        m=np.isfinite(w)&np.isfinite(e)&np.isfinite(th)
        if flag:m&=u
        if m.sum()<1 or not np.isfinite(bc+pf):continue
        # robust: weighted mean, error = max(formal, scatter)
        W=1/e[m]**2;mu=(W*w[m]).sum()/W.sum();c2=(W*(w[m]-mu)**2).sum()
        n=m.sum();s=W.sum()**-.5
        thr=np.radians(th[m].mean())
        mu_p=np.nanmean(arr(r['mu'])) if r['mu'] else np.nan
        out.append((2010+((t[m].mean()+bc)/1e9/86400-0)/365.25, thr,mu,s,pf,n,c2,np.nanmean(cf[m]),np.median(w[m]),float(r['ac_rate'] or 'nan'),0 if int(r['ccd_proc_flags'] is None) else 0,r['multipeak']=='true',float(r['g_mag'] or 'nan'),int(r['transit_id']),float(r['zeta'] or 'nan')))
    d=np.array(out,dtype=[(k,float) for k in 't th w s pf n c2 cf med acr x mp g tid zeta'.split()])
    return np.sort(d,order='t')

from scipy.optimize import least_squares
def kep(M,e):
    E=M+e*np.sin(M)
    for _ in range(15):E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def design(d,P,e,tp,col):
    t=d['t']-2017.5;s,c=np.sin(d['th']),np.cos(d['th']);E=kep(2*np.pi*(t-tp)/P,e);X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E)
    L=[s,c,t*s,t*c,d['pf'],X*c,X*s,Y*c,Y*s]
    if col:L.append(np.where(np.isfinite(d['cf']),d['cf']-np.nanmean(d['cf']),0))
    return np.column_stack(L)
def solve(d,p,col,jit):
    w=1/np.hypot(d['s'],jit);A=design(d,*p,col);b=np.linalg.lstsq(A*w[:,None],d['w']*w,rcond=None)[0];return b,(d['w']-A@b)*w
def camp(b):
    A,B,F,G=b[5:9];u=(A*A+B*B+F*F+G*G)/2;v=A*G-B*F;a=np.sqrt(u+np.sqrt(u*u-v*v));ci=v/a**2
    wpO=np.arctan2(B-F,A+G);wmO=np.arctan2(-B-F,A-G);w=(wpO+wmO)/2;O=(wpO-wmO)/2
    if O<0:O+=np.pi;w+=np.pi
    if O>=np.pi:O-=np.pi;w-=np.pi
    return a,np.degrees(np.arccos(ci)),w%(2*np.pi),O
def fit(d,p0,col,jit):
    f=lambda q:solve(d,(q[0],np.hypot(q[1],q[2]),q[3]+0*q[0],),col,jit)[1]
    # parametrise by k=e cos w', h = e sin w' is degenerate with tp, so use (P,e,tp) with several starts
    best=None
    for tp in p0[2]+p0[0]*np.arange(-.4,.5,.2):
        r=least_squares(lambda q:solve(d,(q[0],abs(q[1]),q[2]),col,jit)[1],(p0[0],p0[1],tp),x_scale=(.01,.02,.05))
        if best is None or r.cost<best.cost:best=r
    q=best.x;return (q[0],abs(q[1]),q[2]),2*best.cost
def summ(p,b,bias):
    a,i,w,O=camp(b);pl=b[4]+bias;return dict(P=p[0]*365.25,e=p[1],tp=p[2],a0=a,i=i,w=np.degrees(w),O=np.degrees(O),plx=pl,f=(a/pl)**3/p[0]**2)
if __name__=='__main__':
    out={}
    for n,P,bias,col in(('A',920.8/365.25,.0544,0),('B',274.27/365.25,.0657,0),('B',274.27/365.25,.0657,1)):
        d=load(f'raw/{n}_EPOCH_ASTROMETRY.csv');jit=.05
        for _ in range(4):
            p,c=fit(d,(P,.05,-.8*1),col,jit);b,z=solve(d,p,col,jit);k=abs(z)<5;d=d[k]
            for _ in range(8):jit=np.clip(jit*np.sqrt((solve(d,p,col,jit)[1]**2).sum()/(len(d)-12-col)),1e-3,1)
        s=summ(p,b,bias);R=np.random.default_rng(1);B=[]
        for _ in range(150):
            q=d[R.integers(0,len(d),len(d))]
            r=least_squares(lambda x:solve(q,(x[0],abs(x[1]),x[2]),col,jit)[1],p,x_scale=(.01,.02,.05),max_nfev=30).x;B.append(summ((r[0],abs(r[1]),r[2]),solve(q,(r[0],abs(r[1]),r[2]),col,jit)[0],bias))
        e={k:float(1.48*np.median(abs(np.array([x[k] for x in B])-np.median([x[k] for x in B])))) for k in s}
        print(n,'colour' if col else '',len(d),'transits jit %.3f'%jit,{k:'%.4f(%.4f)'%(s[k],e[k]) for k in s});out[n+str(col)]=dict(v={k:float(v) for k,v in s.items()},e=e)
    json.dump(out,open('refit.json','w'),indent=1)
