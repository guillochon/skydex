import json,os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from galactic import *
o=[pickle.load(open(f'nest/minus_2.3_{s}.pkl','rb')) for s in (1,2)]
res={}
for s,(q0,CC) in zip((1,2),o):
    w,q=weights(q0,CC,'BH',K2=30)
    n=np.hypot(q['muE'],q['muN']); nE,nN=q['muE']/n,q['muN']/n
    out={}
    for y in (2027.5,2028.5,2029.5,2030.5):
        dt=(y-(2457616.5+q['t0']-2451545)/365.25-2000)
        # u = source minus lens = -s n + u0*(n1,-n0) in (N,E) -> lens minus source = -(u)*thE
        sN=-(q['u0']*nE)*q['th']+q['muN']*dt; sE=(q['u0']*nN)*q['th']+q['muE']*dt
        out[y]=dict(sep=wq(np.hypot(sN,sE),w).round(1).tolist(),pa=wq(np.degrees(np.arctan2(sE,sN))%360,w).round(1).tolist())
    P={k:wq(q[k],w,(2.5,16,50,84,97.5)).round(3).tolist() for k in ('M','DL','DS','th','piE','tE','vL','u0')}; P['mu']=wq(n,w).round(2).tolist()
    # peculiar velocity relative to local disc rotation (transverse components)
    D=q['DL']; dens_,R,ph=dens(D); ep=np.array([np.sin(ph),np.cos(ph),0*ph]); m=ep*V0-(US+np.array([0,V0,0]))[:,None]
    vl=K*D*(G[0,0]*q['mLE']+G[0,1]*q['mLN'])-el@m; vb=K*D*(G[1,0]*q['mLE']+G[1,1]*q['mLN'])-eb@m; P['vpec']=wq(np.hypot(vl,vb),w,(2.5,16,50,84,97.5)).round(0).tolist(); P['z_pc']=wq(D*np.sin(b)*1000+20,w).round(0).tolist()
    P['p_lt3']=float(w[q['M']<3].sum()/w.sum()); P['imaging']=out; res[s]=P; print(s,json.dumps(P))
json.dump(res,open('predict.json','w'),indent=1)
