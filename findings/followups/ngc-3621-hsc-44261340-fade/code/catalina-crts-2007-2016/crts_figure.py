"""Figure: CRTS public transients (2007-11 to 2016-11) closest to HSC 44261340, from crts_near.json, with
2-degree boxes showing the Siding Spring Survey field size for scale. Run after crts_map.py.
uv run --no-project -q --with numpy,matplotlib python crts_figure.py"""
import json
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
d = json.loads((HERE / "crts_near.json").read_text())
RA0, DEC0 = 169.553735, -32.828286
cd = np.cos(np.deg2rad(DEC0))
col = {"Supernova": "#e8590c", "CV": "#1971c2", "Unknown": "#868e96", "Var": "#2f9e44"}
fig, ax = plt.subplots(figsize=(6.2, 5.6), layout="constrained")
for e in d["events"]:
    x, y = (e["ra"] - RA0) * cd, e["dec"] - DEC0
    ax.scatter(x, y, s=36, color=col.get(e["cls"], "k"), zorder=3)
    if e["sep_arcmin"] < 240:
        ax.annotate(f"{e['date'][:7]}", (x, y), xytext=(4, 4), textcoords="offset points", fontsize=7)
ax.add_patch(plt.Rectangle((-1, -1), 2, 2, fill=False, ls="--", color="k", lw=0.8))
ax.scatter(0, 0, marker="*", s=220, color="gold", edgecolor="k", zorder=4)
for k, c in col.items():
    ax.scatter([], [], color=c, label=k)
ax.scatter([], [], marker="*", s=120, color="gold", edgecolor="k", label="HSC 44261340")
ax.plot([], [], ls="--", color="k", lw=0.8, label="2° × 2° (one SSS field)")
ax.legend(fontsize=7, loc="upper left")
ax.set_xlim(11, -11); ax.set_ylim(-11, 11); ax.set_aspect("equal")
ax.set_xlabel("ΔRA cos δ (deg, east left)"); ax.set_ylabel("ΔDec (deg)")
ax.set_title("Nearest CRTS public transients, 2007–2016", fontsize=10)
fig.savefig(HERE / "crts_figure.png", dpi=110)
print("wrote crts_figure.png")
