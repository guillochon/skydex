"""Summary figure for the 2004-2013 archive sweep of HSC 44261340, from the committed result files.
Top: ESO continuum-band (1999-2010, including pre-fade checks) forced photometry relative to the 2003 HST brightness (1 = unchanged, 0 = gone).
Bottom: 3-sigma limits on a new point source (outburst) at the star, absolute AB magnitude, per epoch.
Run: uv run --no-project -q --with numpy,matplotlib python summary_figure.py"""
import json, csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = Path(__file__).resolve().parent
eso = json.loads((H / "eso" / "eso_results.json").read_text())["datasets"]
uv = json.loads((H / "uv" / "results.json").read_text())
nl = json.loads((H / "noirlab" / "noirlab_results.json").read_text())["optical"]
fig, (a, b) = plt.subplots(2, 1, figsize=(9, 7.2), sharex=True, layout="constrained")
for ax in (a, b):
    ax.axvspan(2004.4, 2012.9, color="#fff3bf", zorder=0)
cont = [d for d in eso if d.get("F_now_uJy") is not None and "systematics" not in d["verdict"] and d["F_pred_uJy"] and d["F_pred_uJy"] > 0.1]
for d in cont:
    red = any(k in d["dataset"] for k in ("Rc", "691", "R_SPECIAL", "I_BESS", "Halpha/4500", "H_Alpha/4500"))
    c = "#c92a2a" if red else "#2b8a3e"
    a.errorbar(d["decimal_year"], d["obs_over_pred"], yerr=d["obs_over_pred_err"], fmt="o", color=c, ms=5, capsize=2)
    if d["in_window"] and (("Rc" in d["dataset"]) or ("691" in d["dataset"])):
        a.annotate(f"{d['dataset'].split()[0]} {d['dataset'].split()[-1].split('#')[-1].split('_ESO')[0]}\n{d['z_vs_present']:+.1f}σ",
                   (d["decimal_year"], d["obs_over_pred"]), xytext=(6, -18), textcoords="offset points", fontsize=7)
a.axhline(1, ls="--", color="k", lw=0.8); a.axhline(0, color="k", lw=0.8)
a.errorbar([], [], fmt="o", color="#c92a2a", label="R / I / 691 nm continuum"); a.errorbar([], [], fmt="o", color="#2b8a3e", label="V-like bands")
a.set_ylim(-1.2, 2.6); a.set_ylabel("flux / 2003 prediction")
a.set_title("ESO imaging at the star (1999–2001: pre-fade checks; shaded: disappearance window)", fontsize=10); a.legend(fontsize=8, loc="upper right")
gv = [r for r in csv.DictReader(open(H / "uv" / "visits.csv"))]
b.scatter([float(r["decyear"]) for r in gv], [float(r["NUV_excess_3sig_lim_absmag"]) for r in gv], marker="s", color="#7048e8", label="GALEX NUV visit")
b.scatter([float(r["decyear"]) for r in gv], [float(r["FUV_excess_3sig_lim_absmag"]) for r in gv], marker="s", facecolor="none", edgecolor="#7048e8", label="GALEX FUV visit")
for f, m in (("UVW2", "v"), ("UVM2", "^"), ("UVW1", "<")):
    ep = [e for e in uv["swift_uvot"]["filters"][f]["epochs"] if e["in_window"]]
    b.scatter([e["decyear"] for e in ep], [e["lim3_absmag"] for e in ep], marker=m, color="#1971c2", s=22, label=f"Swift {f}")
yr = lambda s: int(s[:4]) + (int(s[5:7]) - 0.5) / 12
b.scatter([yr(r["night"]) for r in nl], [r["M_outburst_limit"] for r in nl], marker="D", color="#e8590c", s=22, label="CTIO 0.9 m / 4 m Mosaic")
ew = [d for d in cont if d["in_window"]]
b.scatter([d["decimal_year"] for d in ew], [d["M_lim3_ab"] for d in ew], marker="o", color="#c92a2a", s=18, label="ESO FORS2 / WFI")
b.axhline(-6.46, color="k", ls=":", lw=0.9); b.text(1999.2, -6.3, "pre-fade star, M_I = −6.5", fontsize=7)
b.set_ylim(-3.4, -10); b.set_ylabel("3σ limit on new source (abs. AB mag)"); b.set_xlabel("year")
b.set_title("Outburst limits inside the disappearance window (shaded)", fontsize=10)
b.legend(fontsize=7, ncol=2, loc="lower left"); b.set_xlim(1998.8, 2013.3)
fig.savefig(H / "summary.png", dpi=110); print("wrote summary.png (the committed figure is this, converted to WebP)")
