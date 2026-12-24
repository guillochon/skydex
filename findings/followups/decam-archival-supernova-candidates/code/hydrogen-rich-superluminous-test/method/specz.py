"""Independent redshift for the galaxy: SPHEREx + griz (+WISE) with non-negative EAZY/FSPS template mixes."""
import numpy as np,pandas as pd,glob,sys; from scipy.optimize import nnls
L=np.geomspace(.08,8,6000); TT=[]
for f in sorted(glob.glob('raw/eazy/t*.dat')):
    a=np.loadtxt(f)[:,:2]; TT.append(np.interp(L*1e4,a[:,0],a[:,1])*(L*1e4)**2)   # f_nu
TT=np.array(TT); TT/=TT[:,np.argmin(abs(L-1))][:,None]
s=pd.read_csv('spx/out/spectrum_dgb01.csv'); s=s[(s.err_ujy>0)&(s.lam_um<4.4)]
P=pd.read_csv('spx/out/phot_dgb01.csv')
R=lambda l:np.select([l<1.10,l<1.63,l<2.42,l<3.83,l<4.42],[39,41,41,35,112],128)
opt=[(.4730,.13,8.626,3.237),(.6420,.15,24.310,2.176),(.7840,.15,37.870,1.595),(.9260,.15,49.930,1.217)]  # DECam eff. wavelength, width, flux nMgy, R_lambda; Tractor flux of the galaxy
ebv=.0294
def bins(s): return [(l,h,f*10**(.4*ebv*(.36*(1.0/l)**1.6)*3.1),np.hypot(e,.03*f)) for l,h,f,e in zip(s.lam_lo,s.lam_hi,s.flux_ujy,s.err_ujy)]
def model(z,sp,op):
    lo=L*(1+z); M=[]
    for l,h,_,_ in sp:
        c=np.sqrt(l*h); sg=c/R(c)/2.355; w=np.exp(-.5*((lo-c)/np.hypot(sg,(h-l)/3.46))**2); w*=np.gradient(lo); M.append(TT@w/w.sum())
    for c,wd,_,_ in op: w=((lo>c-wd/2)&(lo<c+wd/2))*np.gradient(lo); M.append(TT@w/w.sum())
    return np.array(M)
def scan(s,op=opt,scale=True,Z=np.arange(.02,1.0,.005)):
    sp=bins(s); y=np.array([b[2] for b in sp]+[f*3.631*10**(.4*r*ebv) for _,_,f,r in op]); e=np.array([b[3] for b in sp]+[.04*3.631*f for _,_,f,_ in op]); C=[]; n=len(sp)
    for z in Z:
        M=model(z,sp,op); best=1e99
        # SPHEREx to optical scale is free within 15 percent (PSF fit of an extended galaxy)
        for q in ([.85,.9,.95,1.,1.05,1.1,1.15] if scale and op else [1.]):
            yy=y.copy(); ee=e.copy(); yy[:n]*=q; ee[:n]*=q; best=min(best,nnls(M/ee[:,None],yy/ee)[1]**2+((q-1)/.1)**2)
        C.append(best)
    C=np.array(C); i=C.argmin(); p=np.exp(-.5*(C-C.min())*min(1,(len(y)-6)/C.min())); c=np.cumsum(p)/p.sum(); return Z[i],C.min(),len(y),np.interp([.025,.16,.5,.84,.975],c,Z),C
if __name__=='__main__':
    print('all        ',scan(s)[:4]); print('SPHEREx only',scan(s,[])[:4]); print('griz only   ',scan(s[:0],opt)[:4])
    sys.path.insert(0,'spx/scripts'); Z=np.arange(.02,1.0,.005); np.savetxt('out/zscan.txt',np.c_[Z,scan(s)[4],scan(s,[])[4]])
    rng=np.random.default_rng(2)
    b=s.sample(frac=1,random_state=1); print('odd bins',scan(s[::2])[:4]); print('even bins',scan(s[1::2])[:4])
