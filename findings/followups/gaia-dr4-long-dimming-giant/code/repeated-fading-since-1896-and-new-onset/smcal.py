"""SkyMapper epochs as magnitudes below normal (2019.25 same filter)"""
import pandas as pd
d=pd.read_csv("findings/code/gaia-dr4-long-dimming-giant/skymapper_epochs.csv");r=d[d.year.between(2019.24,2019.27)].groupby("filter").mag.mean();d["fainter"]=d.mag-d["filter"].map(r);d.to_csv("sm.csv",index=False)
print(d[d["filter"].isin(list("griz"))].round(3).to_string())
