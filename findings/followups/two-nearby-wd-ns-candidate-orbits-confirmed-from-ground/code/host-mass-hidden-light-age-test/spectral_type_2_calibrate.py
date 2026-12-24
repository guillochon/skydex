"""Spectral type of WDJ0600-2930 from its DR4 XP spectrum, against white dwarfs of known type and similar temperature."""
import gaiaxpy as g,numpy as np,pandas as pd,glob,os,sys,io,contextlib
wl=np.arange(380,921,4.)
def cal(f):
    p=f.replace('.csv','.npy')
    if os.path.exists(p):return np.load(p)
    with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):
        s,_=g.calibrate(f,sampling=wl,save_file=False)
    a=np.array([s.flux.iloc[0],s.flux_error.iloc[0]]);np.save(p,a);return a
if __name__=='__main__':
    c=pd.read_csv('ctl.csv',dtype={'GaiaEDR3':str});n=0
    for s in c.GaiaEDR3:
        f=f'ctl/{s}.csv'
        if os.path.exists(f):
            try:cal(f);n+=1
            except Exception as e:print(s,repr(e)[:80])
    for q in 'AB':cal(f'raw/{q}_MEAN_SPECTRUM_XP.csv')
    print(n)
