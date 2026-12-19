"""Clean ATLAS forced photometry (lc/*.csv), stack per night and per season at the star and six control positions.
ATLAS fluxes are difference-image fluxes (uJy) relative to the ATLAS reference stack, which contains whatever was
at the position when the references were made (2016-2018 and later). Writes atlas_results.json."""
import glob, json, os, numpy as np, pandas as pd
MU = 29.11
def load(f):
    d = pd.read_csv(f, sep=r"\s+"); d.columns = [c.lstrip("#") for c in d.columns]
    n0 = len(d)
    d = d[(d.err == 0) & (d.duJy > 0) & (d.duJy < 120) & (d["chi/N"] < 5) & (d.mag5sig > 17.5)]
    return d, n0
def wm(f, e):
    w = 1/e**2; m = (f*w).sum()/w.sum(); s = 1/np.sqrt(w.sum()); chi = ((f-m)**2*w).sum()/max(len(f)-1, 1)
    return m, s*max(1, np.sqrt(chi)), chi
out = {}
for f in sorted(glob.glob("lc/*.csv")):
    name = os.path.basename(f)[:-4]; d, n0 = load(f)
    d["night"] = np.floor(d.MJD - 0.3).astype(int)
    nights = []
    for (n, F), g in d.groupby(["night", "F"]):
        m, s, _ = wm(g.uJy.values, g.duJy.values); nights.append(dict(night=int(n), F=F, n=len(g), f=m, e=s))
    N = pd.DataFrame(nights); N["snr"] = N.f/N.e
    N["year"] = (2000 + (N.night - 51544.5)/365.25)
    N["season"] = np.floor(N.year - 0.75).astype(int)   # ATLAS sees NGC 3621 roughly Nov-Jul; season named by start year
    seasons = {}
    for (s, F), g in N.groupby(["season", "F"]):
        m, e, chi = wm(g.f.values, g.e.values)
        seasons[f"{s}-{s+1} {F}"] = dict(nights=len(g), mean=round(m, 2), err=round(e, 2), chi2nu=round(chi, 2))
    allc = {F: dict(zip(("mean", "err", "chi2nu"), [round(x, 2) for x in wm(g.f.values, g.e.values)])) for F, g in N.groupby("F")}
    out[name] = dict(n_raw=n0, n_clean=len(d), n_nights=len(N), mjd_range=[float(d.MJD.min()), float(d.MJD.max())],
                     nights_snr_gt5=N[N.snr > 5][["night", "F", "n", "f", "e"]].round(2).to_dict("records"),
                     nights_snr_lt_m5=int((N.snr < -5).sum()), night_snr_std=round(float(N.snr.std()), 2),
                     median_night_err={F: round(float(g.e.median()), 1) for F, g in N.groupby("F")},
                     seasons=seasons, all=allc)
    if name == "star": N.to_csv("star_nights.csv", index=False)
json.dump(out, open("atlas_results.json", "w"), indent=1)
for k, v in out.items():
    print(k, "clean", v["n_clean"], "/", v["n_raw"], "nights", v["n_nights"], "snr std", v["night_snr_std"], ">5sig nights", len(v["nights_snr_gt5"]), "<-5sig", v["nights_snr_lt_m5"], "med night err", v["median_night_err"], "all", v["all"])
print("\nstar seasons:"); [print(" ", k, s) for k, s in out["star"]["seasons"].items()]
print("star >5sig nights:", out["star"]["nights_snr_gt5"])

# ---- limits at the star ----
ab = lambda f: -2.5*np.log10(f) + 23.9
L = {}
for F in "co":
    s = {k: v for k, v in out["star"]["seasons"].items() if k.endswith(F) and v["nights"] >= 5}
    m = np.array([v["mean"] for v in s.values()]); e = np.array([v["err"] for v in s.values()])
    w = 1/e**2; mu = float((m*w).sum()/w.sum())
    dev = (m - mu)/e; i = int(np.argmax(np.abs(dev)))
    best = float(3*e.min())
    e1 = out["star"]["median_night_err"][F]
    L[F] = dict(seasons_used=len(m), star_mean_uJy=round(mu, 2), season_chi2nu=round(float((dev**2).sum()/(len(m)-1)), 2),
                worst_season=list(s)[i], worst_dev_sigma=round(float(dev[i]), 1),
                best_season_3sig_change_uJy=round(best, 1), best_season_3sig_ab=round(float(ab(best)), 2), best_season_3sig_M=round(float(ab(best) - MU), 1),
                night_5sig_uJy=round(5*e1, 0), night_5sig_ab=round(float(ab(5*e1)), 2), night_5sig_M=round(float(ab(5*e1) - MU), 1),
                control_all_means_uJy=[out[f"ctrl{k}"]["all"][F]["mean"] for k in range(6)])
N = pd.read_csv("star_nights.csv"); sn = N[(N.night > 60405) & (N.night < 60520)]
L["sn2024ggi_window"] = dict(mjd=[60405, 60520], nights=len(sn), mean_snr=round(float(sn.snr.mean()), 2), max_abs_snr=round(float(sn.snr.abs().max()), 1))
out["limits"] = L
json.dump(out, open("atlas_results.json", "w"), indent=1, default=float)
print(json.dumps(L, indent=1, default=float))
