"""Figure: track stacks at the predicted place and the decoy scores.   python figure.py MAPDIR out.png"""
import json, re, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import stack as K
G = json.load(open("groups_all.json")); INK, SUB, BLUE, OR = "#191919", "#666666", "#257de0", "#f47230"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.edgecolor": "#c8c8c8", "xtick.color": SUB, "ytick.color": SUB, "axes.labelcolor": SUB})
def frames(name):
    F = []
    for s in G[name]:
        f, _, pat = s.partition(":"); F += [r for r in json.load(open(f)) if K.usable(r) and re.search(pat or ".", f"{r['date']} {r['band']} {r['filter']} {r['name']}")]
    return F
fig = plt.figure(figsize=(9.6, 6.2), dpi=125); gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=.38, wspace=.12, left=.07, right=.98, top=.9, bottom=.085)
c = len(K.q) // 2; h = 30
for j, (n, t) in enumerate((("CFHT new 2011-2013", "CFHT MegaCam, 2011–2013"), ("DECam DES 2013-2018", "DECam (DES), 2013–2018"), ("HSC new 2017-2019", "Subaru HSC, 2017–2019"))):
    F = frames(n); o = K.summary(F, sys.argv[1]); S = K.score(F, sys.argv[1])[0]; ax = fig.add_subplot(gs[0, j])
    ax.imshow(S[c - h:c + h + 1, c - h:c + h + 1], origin="lower", extent=[-6.1, 6.1, -6.1, 6.1], cmap="Greys", vmin=-3, vmax=8, interpolation="nearest"); ax.set_facecolor("#ffffff"); ax.invert_xaxis()
    for a, b in (((1.3, 2.6), (0, 0)), ((-1.3, -2.6), (0, 0)), ((0, 0), (1.3, 2.6)), ((0, 0), (-1.3, -2.6))): ax.plot(a, b, color=OR, lw=1.6)
    ax.set_title(f"{t}\n{o['n_used']} frames, S/N {o['score']:.1f}", fontsize=9.5, color=INK, loc="left"); ax.set_xlabel("offset east [arcsec]", fontsize=8); ax.set_xticks([-5, 0, 5]); ax.set_yticks([-5, 0, 5])
    if j == 0: ax.set_ylabel("offset north [arcsec]", fontsize=8)
F = frames("all new data"); o = K.summary(F, sys.argv[1]); S = K.score(F, sys.argv[1])[0]; v = S[(K.RAD > 5) & (K.RAD < 38) & np.isfinite(S)]
ax = fig.add_subplot(gs[1, :]); ax.hist(v, bins=np.arange(-7, 17, .25), color=BLUE, rwidth=.88); ax.set_yscale("log"); ax.set_ylim(.6, 6e4)
ax.axvline(o["score"], color=OR, lw=2); ax.text(o["score"] - .25, 6e3, f"HV17020 at the predicted\nposition: {o['score']:.1f}", ha="right", va="center"); ax.text(v.max() + .4, 25, f"highest decoy {v.max():.1f}", va="center", color=SUB)
ax.set_title(f"All {o['n_used']} new frames together: score at the prediction against {len(v):,} decoy offsets in the same images", fontsize=9.5, loc="left"); ax.set_xlabel("track-stack S/N", fontsize=8); ax.set_ylabel("decoy offsets per bin", fontsize=8); ax.set_xlim(-7, 17)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.text(.07, .965, "Images not used in the entry, stacked along the orbit fitted to its 17 positions (no search in position or rate)", fontsize=10.5, weight="bold")
fig.savefig(sys.argv[2]); print("max decoy", v.max(), "score", o["score"])
from PIL import Image
im = Image.open(sys.argv[2]).convert("P", palette=Image.ADAPTIVE, colors=64); im.save(sys.argv[2], optimize=True)
