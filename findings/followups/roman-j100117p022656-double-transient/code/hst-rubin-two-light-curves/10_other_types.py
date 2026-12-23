from snfit import *
# 8% template error floor for every type, dust-free to E(B-V)=1.5; at the galaxy redshift and free z
for c in 'AB': D[c][3]=np.hypot(D[c][3],.08*D[c][2])
def go(src,z):
    M=mk(src);o=[]
    for c,ts in(('A',[61345,61360,61372,61382]),('B',[61365,61375,61385,61398])):
        try:r=one(M,src,z,D[c],ts)
        except Exception as e: return None
        M.set(z=z,t0=r[1][0],amplitude=1e-12*max(r[2],1e-9),hebv=0.);o.append((r[0],r[1][0],r[1][1],M.source_peakabsmag('bessellb','ab',cosmo=cosmo) if r[2]>0 else 0))
    return o
import sys
for s in sys.argv[1:]:
    for z in(.771,1.0,1.4):
        try:o=go(s,z)
        except Exception as e:o=repr(e)[:60]
        print(s,z,[tuple(np.round(x,2)) for x in o] if o and not isinstance(o,str) else o,flush=True)
