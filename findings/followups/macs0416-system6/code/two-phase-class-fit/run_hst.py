from phot import *
import re
from concurrent.futures import ThreadPoolExecutor
F=sorted(glob.glob('cut/h_*.fits'))
EE26={'f105w':.735,'f110w':.725,'f125w':.700,'f140w':.679,'f160w':.655}  # r=0.26, WFC3 handbook, annulus term below
px=.0642
def frames(b,sel):return [Frame(f,px,20) for f in F if f'h_{b}_' in f and sel(f.split('_')[2])]
def stackref(fs):
    base=fs[len(fs)//2];R=base.im();ims=[]
    for k in fs:
        if k is base:ims.append(R);continue
        D,_,s,c=diff(k,None,.09,refimg=R);ims.append(D+R)
    return np.nanmedian(ims,0),base
def go(b):
    out=[]
    refs=frames(b,lambda d:'2014-07-01'<d<'2014-09-02')[-6:]
    allR,_=stackref(refs)
    np.save(f'cut/ref_{b}.npy',allR)
    new=[f for f in F if f'h_{b}_' in f and (f.split('_')[2]>'2019' or (b=='f140w' and not '2014-07-01'<f.split('_')[2]<'2014-10-01'))]
    # one held-out 2014 visit as a null
    ho=[f for f in F if f'h_{b}_' in f and '2014-08-2'<f.split('_')[2]<'2014-09-02'][:2]
    for f in new+ho:
        fr=Frame(f,px,20);R=allR
        if f in ho: R,_=stackref([k for k in refs if abs(k.hd['MJD']-fr.hd['MJD'])>.01])
        D,Rf,s,sc=diff(fr,None,.09,refimg=R)
        fits.writeto('cut/D_'+f.split('h_')[1],D.astype('f4'),fr.w.to_header(),overwrite=True)
        for rad,ee in((.26,EE26[b]),(.15,EE26[b]*.80)):
            m=measure(D,Rf,fr,rad,.6,.9,ee,0,b)
            out+=[(b,f.split('_')[2],f.split('_')[3][:9],fr.hd['MJD'],rad)+x[1:]+(s[0],s[1],sc) for x in m]
    return out
if __name__=='__main__':
    B=sys.argv[1:]
    o=sum(map(go,B),[])
    d=pd.DataFrame(o,columns='band date visit mjd rad src nJy scatter nctrl dx dy scale'.split());d.to_csv(f'hst_phot_{B[0]}.csv',index=False)
    print(d[d.rad==.26].round(3).to_string())
