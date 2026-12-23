"""Calibrate DECam frames: per band, frame zero points from field stars; star's change against its own quiet level. For B also relative to the 5.2" neighbour."""
import numpy as np,pandas as pd,sys
from relcal import relcal
D=pd.read_csv("dc_all.csv");Q=dict(A=lambda t:t<58127.5,B=lambda t:(t<58320)|(t>58450),C=lambda t:np.ones(len(t),bool));o=[]
for (k,b),g in D.groupby(["k","band"]):
    r=relcal(g,Q[k],floor=.005,span=2.4)
    if r is None: print("no solution",k,b,g.id.nunique());continue
    o.append(r[0])
A=pd.concat(o).sort_values(["k","mjd"]);A["date"]=(pd.to_datetime(A.mjd+2400000.5,unit="D",origin="julian")).dt.strftime("%Y-%m-%d %H:%M")
n=D[D.sid==6447828831467402880].set_index("id").flux;A["dn"]=-2.5*np.log10(A.flux/A.id.map(n));A.loc[A.k!="B","dn"]=np.nan
A.to_csv("dc_star.csv",index=False)
if len(sys.argv)>1: A=A[A.k.isin(list(sys.argv[1]))]
print(A[["k","date","mjd","band","dm","e","cs","cmed","cmax","nc","dn","fwhm","resid"]].round(3).to_string())
