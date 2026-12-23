import pandas as pd,numpy as np
from relcal import relcal
Q=dict(A=lambda t:t<58127.5,B=lambda t:(t<58320)|(t>58450),C=lambda t:np.ones(len(t),bool))
o=[]
for k in "ACB":
    D=pd.read_csv(f"sm_{k}.csv")
    for (b,s),g in D.assign(sh=D.exp<50).groupby(["band","sh"]):
        r=relcal(g,Q[k])
        if r is None: continue
        X,F=r;X["short"]=s;o.append(X)
A=pd.concat(o).sort_values(["k","mjd"]);A["date"]=pd.to_datetime(A.mjd+2400000.5,unit="D",origin="julian").dt.strftime("%Y-%m-%d");A.to_csv("sm_star.csv",index=False)
print(A[(A.exp>50)|(A.me<.15)][["k","date","mjd","band","exp","dm","e","cs","cmed","cmax","nc","fwhm","cov","resid","off"]].round(3).to_string())
