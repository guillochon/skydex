import json,io,pandas as pd,numpy as np
def L(n):
    d=pd.read_csv(io.StringIO("\n".join(json.load(open(f"dlc_{n}.json")))));d["yr"]=2000+(d.date_jd-2451545)/365.25;return d
if __name__=="__main__":
    d=L("t");x=d[d.magcal_magdep.notna()&(d.magcal_magdep<50)]
    x=x.assign(sep=np.hypot((x.ra_deg-241.08788)*3600*.51,(x.dec_deg+59.32328)*3600))
    print(x[["yr","series","plate_number","magcal_magdep","limiting_mag_local","fwhm_deg","sep","aflags"]].round(3).to_string())
    y=d[(d.limiting_mag_local>16.2)];y=y.assign(dec=(y.yr//2)*2,det=y.magcal_magdep<50);print(y.groupby("dec").agg(n=("det","size"),det=("det","sum"),lim=("limiting_mag_local","max")).to_string())
    print(d.time_accuracy_days.describe())
