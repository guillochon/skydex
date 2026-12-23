import sys
from variants import *
i,n=int(sys.argv[1]),int(sys.argv[2])
R={}
for k in range(len(M))[i::n]:
    F=Fit(dts=FD);lz,post=F.template(k);R[str(k)]=logsumexp(post,axis=(0,2))+np.log(len(FD))
np.savez(f'fd_{i}.npz',**R)
