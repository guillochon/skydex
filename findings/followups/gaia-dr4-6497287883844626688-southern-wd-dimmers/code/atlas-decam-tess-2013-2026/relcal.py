"""Relative calibration shared by the SkyMapper and DECam tables: per band, solve frame zero points and mean star magnitudes; report the target and same-magnitude field stars.
relcal(T, band) -> frame table with the target's change (mag), error, and the comparison-star scatter in that frame."""
import numpy as np,pandas as pd
def relcal(T,quiet=None,floor=.01,span=2.0,nmin=3):
    """quiet(mjd)->bool: frames that define the target's own normal level. T is one band."""
    T=T[(T.flux>0)&(T["cov"]>.9)].copy();T["m"]=-2.5*np.log10(T.flux);T["me"]=np.hypot(1.0857*T.err/T.flux,.0)
    tgt=T.sep<1;col=(T.bp-T.rp);F=T[~tgt&(T.me<.06)&(T.vf!="VARIABLE")&(col<2.5)].copy()
    nf=F.id.nunique();c=F.groupby("sid").id.nunique();F=F[F.sid.isin(c[c>=min(nmin,max(2,nf*.4))].index)]
    if F.empty: return None
    F["zs"]=F.groupby("sid").m.transform("median")
    F["w"]=1/(F.me**2+floor**2);zp=None
    med=F.g+0.0
    # start from Gaia magnitude so frames with different exposure times are on one scale
    z=(F.m-F.g).groupby(F.id).median();
    for _ in range(12):
        F["r"]=F.m-F.id.map(z);s=F.groupby("sid").r.median();F["d"]=F.r-F.sid.map(s);z=z+F.groupby("id").d.median()
    F["d"]=F.m-F.id.map(z)-F.sid.map(s);X=T[tgt].copy();X["c"]=X.m-X.id.map(z);g0=X.g.iloc[0]
    q=quiet(X.mjd) if quiet else np.ones(len(X),bool);b=np.average(X.c[q],weights=1/(X.me[q]**2+floor**2)) if q.sum() else np.nan
    X["dm"]=X.c-b;k=F[abs(F.g-g0)<span/2];st=k.groupby("id").d.agg(lambda v:1.4826*np.median(abs(v-v.median())));X["cs"]=X.id.map(st);X["cmed"]=X.id.map(k.groupby("id").d.median());X["cmax"]=X.id.map(k.groupby("id").d.max());X["nc"]=X.id.map(k.groupby("id").size())
    X["zpe"]=X.id.map(F.groupby("id").d.std()/np.sqrt(F.groupby("id").size()));X["e"]=np.sqrt(X.me**2+X.zpe.fillna(.02)**2+floor**2)
    return X,F
