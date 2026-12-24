import numpy as np,pandas as pd,sys;sys.path.insert(0,'s')
import gaiaxpy
from gaiaxpy import simulate,convert
wl=np.arange(300,1101,1.);cen=np.arange(330,1060,4.);h=6.62607e-34*2.998e8
rows=[]
for i,c in enumerate(cen):
    f=np.exp(-.5*((wl-c)/2.0)**2)*1e-18;rows.append((i+1,f))
rows.append((len(cen)+1,np.ones(len(wl))*1e-19))
df=pd.DataFrame(rows,columns=['source_id','flux'])
s,_=simulate(df,wl,save_file=False,disable_info=True);print(s.shape,list(s.columns))
s.to_pickle('sim.pkl')
