import pandas as pd, numpy as np
RA, DEC = 169.553735, -32.828286
d = pd.read_csv("../eso_raw.csv")
d["t"] = pd.to_datetime(d.date_obs.str[:19])
w = d[(d.t >= "2004-05-26") & (d.t <= "2013-01-02")].copy()
w["sep_arcmin"] = 60*np.hypot((w.ra-RA)*np.cos(np.radians(DEC)), w.dec-DEC)
w["night"] = w.date_obs.str[:10]
g = w.groupby(["instrument","dp_tech","prog_id","night","filter_path"], dropna=False).agg(n=("dp_id","size"), exp=("exposure","sum"), smin=("sep_arcmin","min"), smax=("sep_arcmin","max"), obj=("object","first"))
pd.set_option("display.width",250); pd.set_option("display.max_rows",500)
print(g.round(2))
w.to_csv("window_frames.csv", index=False)
