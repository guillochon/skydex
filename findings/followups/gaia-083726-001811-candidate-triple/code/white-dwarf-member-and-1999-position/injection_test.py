import sys,numpy as np
import sdss_offset as sd
from scipy.ndimage import spline_filter
mag={'g':(21.0,20.35),'r':(19.8,20.35),'i':(18.06,20.33),'z':(17.05,20.35)}
real={k:v for k,v in sd.data.items()}
rng=np.random.default_rng(1);run=sys.argv[1]
for name,v in dict(shared=(-.249,-.744),background=(-.17,-1.27)).items():
    out=[]
    for n in range(8):
        for b in 'griz':
            t,J,P,s=real[run,b];q=P[n%len(P)][1]
            fl=[10**(-.4*(m-22.5)) for m in mag[b]];c=rng.uniform(-.2,.2,2)
            m=sd.model(spline_filter(q),J,np.array([c,c+v]),fl)
            sd.data[run,b]=(m+rng.normal(0,s,m.shape),J,P,s)
        z,e,c,_,C,F=sd.fit(run,(n+1)%4,'griz');out.append(z)
    out=np.array(out);print(run,name,v,'recovered',np.median(out,0).round(3),'scatter',out.std(0).round(3),flush=True)
for b in 'griz':sd.data[run,b]=real[run,b]
R=[sd.fit(run,k,'griz') for k in range(6)]
print(run,'REAL griz',np.array([r[0] for r in R]).round(3).tolist(),'dchi2 bg-shared',[round(r[4]['fixedbg'][1]-r[4]['shared'][1]) for r in R],[round(r[2]) for r in R])
