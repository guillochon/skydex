import pandas as pd,numpy as np,warnings;warnings.simplefilter("ignore")
from relcal import relcal
D=pd.read_csv("dc_all.csv")
Y=lambda t:2000+(t-51544.5)/365.25
Q=dict(M=lambda t:(Y(t)<2016.3)|((Y(t)>2017.45)&(Y(t)<2018.87)),P=lambda t:(Y(t)<2016.03),J=lambda t:(Y(t)<2016.2)|(Y(t)>2017));o=[]
for (k,b),g in D.groupby(["k","band"]):
    r=relcal(g,Q[k],floor=.005,span=3.0,nmin=3)
    if r is None: print("no",k,b);continue
    o.append(r[0])
A=pd.concat(o).sort_values(["k","mjd"]);A["yr"]=Y(A.mjd);A["g0"]=D.g.max();
n=D[D.sid==4841120770494862848].set_index("id").flux;A["md"]=-2.5*np.log10(A.id.map(n)/A.flux);A.to_csv("dc_star.csv",index=False)
print(A[["k","yr","band","exp","dm","e","cs","cmed","nc","md","fwhm","peak","sat","resid"]].round(3).to_string())
