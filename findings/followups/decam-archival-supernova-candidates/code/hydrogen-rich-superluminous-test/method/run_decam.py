import sys; sys.path.insert(0,'scripts'); from dia import *
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
b=sys.argv[1]; part=sys.argv[2] if len(sys.argv)>2 else 'all'; Tb={'Y':'z'}.get(b,b)
F=sorted(glob.glob(f'dec2/*_ooi_{b}_*.fits')); mj={}
for f in F:
    H=fits.open(f); mj[f]=H[0].header['MJD-OBS']
off=[f for f in F if mj[f]>57650]
R,mr=stack(off,Tb); print(b,'ref',mr,len(off),flush=True); rows=[];st={}
for f in F:
    if part=='event' and f in off: continue
    if f in off: r2,m2=stack([q for q in off if q!=f],Tb)
    else: r2,m2=R,mr
    try:
        A,m=load(f); o,D,x=run(A,m,r2,m2,Tb,fmin=dict(g=1.5,r=2.,i=3.,z=4.)[Tb]); o['band']=b; o['file']=os.path.basename(f); rows.append(o); st[f'{m["mjd"]:.3f}']=np.array([A[C-30:C+31,C-30:C+31],D[C-30:C+31,C-30:C+31]]); print({k:round(float(v),3) if k not in('band','file') else v for k,v in o.items()},flush=True)
    except Exception as e: print(f,repr(e)[:150],flush=True)
pd.DataFrame(rows).to_csv(f'out/decam_{b}.csv',index=False); np.savez_compressed(f'out/decam_{b}_st.npz',**st)
