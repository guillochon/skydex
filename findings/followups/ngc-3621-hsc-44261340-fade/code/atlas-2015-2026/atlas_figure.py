"""ATLAS season means (c, o) at HSC 44261340 and six control positions 10-11" away, 2015-2026. Writes atlas.webp."""
from PIL import Image
import io
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("atlas_results.json"))
fig, axs = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True, dpi=110)
for ax, F, col in zip(axs, "oc", ("#d9822b", "#2a9d8f")):
    for name, v in ((k, x) for k, x in R.items() if k != "limits"):
        s = [(int(k[:4]) + 0.9, x["mean"], x["err"]) for k, x in v["seasons"].items() if k.endswith(F) and x["nights"] >= 5]
        t, m, e = map(np.array, zip(*s))
        if name == "star": ax.errorbar(t, m, e, fmt="o-", color=col, ms=6, lw=1.5, capsize=3, label="star", zorder=5)
        else: ax.errorbar(t + 0.03*int(name[-1]), m, e, fmt=".", color="0.65", lw=0.7, label="controls" if name == "ctrl0" else None)
    ax.axhline(0, color="k", lw=0.7); ax.axhline(1.97, color="#2e8b57", ls="--", lw=1)
    ax.text(2015.6, 2.6, "2003 star, F814W (1.97 μJy)", color="#2e8b57", fontsize=8)
    ax.axvline(2024.3, color="purple", ls=":", lw=1); ax.text(2024.35, -17, "SN 2024ggi", color="purple", fontsize=8)
    ax.set_ylabel(f"ATLAS {F}: season mean (μJy)"); ax.set_ylim(-22, 12); ax.legend(fontsize=8, loc="lower left", ncol=2, frameon=False)
axs[1].set_xlabel("year"); axs[0].set_title("ATLAS forced photometry (difference fluxes) at HSC 44261340, 2015–2026", fontsize=10)
fig.tight_layout(); buf = io.BytesIO(); fig.savefig(buf, format="png"); buf.seek(0)
Image.open(buf).convert("RGB").save("atlas.webp", quality=82, method=6)
