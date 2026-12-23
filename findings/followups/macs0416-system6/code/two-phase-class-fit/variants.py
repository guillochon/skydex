"""Evidence under other assumptions; free/zero/reversed delay test. usage: variants.py part nparts"""
import sys
from gfit import *
mine=[('A','f140w',TH,163.1,16.7,.12),('B','f140w',TH,8.4,18.,.12)]
my={('A','f150w'):(66.6,6.7),('A','f210m'):(149.9,10.5),('A','f300m'):(192.5,16.),('A','f444w'):(131.1,8.2),('B','f150w'):(83.6,5.8),('B','f210m'):(141.3,11.4),('B','f300m'):(119.1,14.9),('B','f444w'):(76.5,10.5)}
mine+=[(s,b,TJ,*v,.07) for (s,b),v in my.items()]
V={'default':{},'own_phot':dict(obs=mine),'smooth_lens_only':dict(mla=.001,mlb=.001),'delay_66_92':dict(dts=np.arange(66,93,5.)),
'errors_x1.5':dict(obs=[(*o[:4],o[4]*1.5,o[5]*1.5) for o in D],mod=.18,modir=.27),'no_HST':dict(obs=D[2:]),'no_F300M_F444W':dict(obs=[o for o in D if o[1] not in('f300m','f444w')]),
'flat_AV':dict(avflat=True),'flat_M':dict(mflat=True),'IR_model_err_0.35':dict(modir=.35)}
FD=np.r_[np.arange(-120,0,15.),np.arange(0,181,10.)]
if __name__=='__main__':
    i,n=int(sys.argv[1]),int(sys.argv[2])
    for v in list(V)[i::n]:
        z=np.array([Fit(**V[v]).template(k)[0] for k in range(len(M))]);np.save(f'v_{v}.npy',z);print(v,flush=True)
