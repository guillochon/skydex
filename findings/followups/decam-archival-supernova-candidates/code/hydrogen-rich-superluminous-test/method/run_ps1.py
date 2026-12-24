import sys; sys.path.insert(0,'scripts'); from dia import *
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
b=sys.argv[1]; F=[(float(os.path.basename(f)[2:-5]),f) for f in sorted(glob.glob(f'ps1x/{b}_*.fits'))]
seen={}; [seen.setdefault(round(m,3),f) for m,f in F]; F=sorted(seen.items())
off=[f for m,f in F if not 56850<m<57500]; R,mr=stack(off,b); print(b,'ref frames',mr,flush=True)
rows=[];st={}
for n in sorted({int(m) for m,_ in F}):
    fs=[f for m,f in F if int(m)==n]; ev=56850<n<57500
    A,ma=stack(fs,b)
    if A is None: print(n,'skip',len(fs)); continue
    if not ev:
        r2,m2=stack([f for f in off if f not in fs],b)
    else: r2,m2=R,mr
    try: o,D,_=run(A,ma,r2,m2,b); o['n']=ma['n']; rows.append(o); st[f'{n}']=D[C-30:C+31,C-30:C+31]; print({k:round(float(v),3) if k!='band' else v for k,v in o.items()},flush=True)
    except Exception as e: print(n,repr(e)[:100],flush=True)
pd.DataFrame(rows).to_csv(f'out/ps1_{b}.csv',index=False); np.savez_compressed(f'out/ps1_{b}_st.npz',**st)
