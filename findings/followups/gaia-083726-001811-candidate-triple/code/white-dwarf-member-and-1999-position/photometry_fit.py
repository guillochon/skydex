import numpy as np,re,glob
c=2.998e18
def filt(n):
    t=np.loadtxt('mod/f_'+n);return t[:,0],t[:,1]
F={b:filt(f'CTIO_DECam.{b}') for b in 'grz'};F['NUV']=filt('GALEX_GALEX.NUV')
def spec(fn):
    t=open(fn).read();r=re.findall(r'<TD>([\d.eE+-]+)</TD>\s*<TD>([\d.eE+-]+)</TD>',t)
    return np.array(r,float).T if r else np.loadtxt([l for l in t.splitlines() if l and l[0] not in '#<']).T
def ab(w,f,b):
    x,y=F[b];p=np.interp(w,x,y,left=0,right=0);return -2.5*np.log10(np.trapezoid(f*p*w,w)/np.trapezoid(p*c/w,w))-48.6
T=[l.split() for l in open('mod/T_DA').read().splitlines()[2:]]
g=[]
for l in T:
    try:
        v=[float(x) for x in l]
        if len(v)>30:g.append((v[0],v[1],v[2],v[-1]))
    except:break
g=np.array(g)
def mass(te,lg):
    from scipy.interpolate import griddata
    return griddata(g[:,:2]/[1000,1],g[:,2],(te/1000,lg)),griddata(g[:,:2]/[1000,1],np.log10(g[:,3]),(te/1000,lg))
S={}
for fn in glob.glob('mod/k_*.txt'):
    m=re.search(r'k_(\d+)_([\d.]+)\.txt',fn);S[int(m[1]),float(m[2])]=spec(fn)
if __name__=='__main__':
    print(len(S),list(S)[0],S[list(S)[0]].shape,g.shape)
    fl=dict(g=7.0497,r=7.5795,z=6.3304);R=dict(g=3.214,r=2.165,z=1.211,NUV=8.0);E=.03
    obs={b:22.5-2.5*np.log10(v)-R[b]*E for b,v in fl.items()};err=dict(g=.04,r=.05,z=.08)
    print('dereddened',obs)
    nuv=21.68-8*E
    rows=[]
    for (te,lg),(w,f) in S.items():
        if lg not in(7.5,8.0,8.5) :continue
        M,age=mass(te,lg)
        if not np.isfinite(M):continue
        Rr=np.sqrt(6.674e-8*M*1.989e33/10**lg)
        for scale in [1]:
            m={b:ab(w,f,b) for b in ['g','r','z','NUV']}
            ZP=[obs[b]-m[b] for b in 'grz'];wt=np.array([err[b]**-2 for b in 'grz']);off=np.average(ZP,weights=wt);chi=sum(wt*(np.array(ZP)-off)**2)
            d=Rr/np.sqrt(10**(-.4*off))/3.0857e18
            rows.append((chi,te,lg,float(M),10**float(age)/1e9,d,m['NUV']+off))
    print('chi2 Teff logg M age(Gyr) d_pc NUVpred   (observed dereddened NUV %.2f+-0.40)'%nuv)
    for r in sorted(rows,key=lambda r:(r[2],r[1])):
        if r[0]<8:print(np.round(r,2))
