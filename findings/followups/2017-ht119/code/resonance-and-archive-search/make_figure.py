"""Figure: (a) the 5:2 resonant angle of the nominal orbit and clones, (b) libration amplitudes of the clones,
(c) the archival images searched: expected versus measured S/N at the predicted position.

    python make_figure.py <lib_s1.npz> <lib_s3.npz> <coverage.csv> <out.png>
"""
import csv, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def amp(phi):
    p = np.radians(phi.astype(float))
    c = np.angle(np.mean(np.exp(1j * p), axis=0))
    dev = (p - c + np.pi) % (2 * np.pi) - np.pi
    return np.degrees(np.max(np.abs(dev), axis=0)), np.degrees(c) % 360


def main():
    s1, s3, cov, out = sys.argv[1:5]
    a = np.load(s1)
    b = np.load(s3)
    t = a["t_yr"] / 1e6
    fig = plt.figure(figsize=(11, 7.2))
    ax1 = fig.add_axes([0.07, 0.57, 0.55, 0.36])
    ax2 = fig.add_axes([0.70, 0.57, 0.27, 0.36])
    ax3 = fig.add_axes([0.07, 0.08, 0.90, 0.38])
    step = max(1, len(t) // 4000)
    for j in range(1, 6):
        ax1.plot(t[::step], a["phi"][::step, j], ".", ms=0.8, color="0.65")
    ax1.plot(t[::step], a["phi"][::step, 0], ".", ms=1.2, color="#1d4ed8", label="nominal orbit")
    ax1.plot([], [], ".", ms=1.2, color="0.65", label="5 clones")
    ax1.set_xlim(0, t[-1])
    ax1.set_ylim(0, 360)
    ax1.set_yticks([0, 90, 180, 270, 360])
    ax1.set_xlabel("time from 2026 (Myr)")
    ax1.set_ylabel(r"$\phi_{52}=5\lambda-2\lambda_N-3\varpi$ (deg)")
    ax1.legend(loc="upper right", fontsize=8, markerscale=6)
    ax1.set_title("(a) 5:2 resonant angle, 10 Myr", fontsize=10, loc="left")
    A1, _ = amp(a["phi"][:, 1:])
    A3, _ = amp(b["phi"][:, 1:])
    bins = np.arange(0, 185, 5)
    ax2.hist(A1, bins=bins, color="#1d4ed8", alpha=0.7, label=f"1σ clones (n={len(A1)})")
    ax2.hist(A3, bins=bins, color="#f59e0b", alpha=0.6, label=f"3σ clones (n={len(A3)})")
    ax2.axvline(180, color="k", lw=0.8, ls=":")
    ax2.set_xlabel("max |φ − centre| over 10 Myr (deg)")
    ax2.set_ylabel("clones")
    ax2.legend(fontsize=8)
    ax2.set_title("(b) libration amplitude", fontsize=10, loc="left")
    rows = list(csv.DictReader(open(cov)))
    sty = {"already in MPC (skydex discovery arc)": ("o", "#1d4ed8", "in the MPC arc (re-measured here)"),
           "too shallow (expected S/N < 3)": ("v", "0.6", "too shallow (expected S/N < 3)"),
           "blended with a static source (NSC/Legacy Surveys)": ("x", "#dc2626", "on a static source"),
           "not detected at S/N >= 5": ("s", "#f59e0b", "not detected at S/N ≥ 5"),
           "candidate": ("*", "#16a34a", "candidate")}
    seen = set()
    for r in rows:
        y = float(r["utc_mid"][:4]) + (int(r["utc_mid"][5:7]) - 0.5) / 12
        e = float(r["snr_expected"]) if r["snr_expected"] else np.nan
        m, c, lab = sty[r["verdict"]]
        ax3.plot(y, max(e, 0.05), m, color=c, ms=7, mfc="none" if m == "s" else c,
                 label=None if lab in seen else lab)
        seen.add(lab)
        if r["instrument"].startswith("Mosaic"):
            ax3.annotate("Mosaic-II VR", (y, max(e, 0.05)), xytext=(5, 5), textcoords="offset points", fontsize=7)
    ax3.axhline(5, color="k", lw=0.6, ls=":")
    ax3.set_yscale("log")
    ax3.set_ylim(0.05, 40)
    ax3.set_xlim(2008.5, 2023.5)
    ax3.set_xlabel("year")
    ax3.set_ylabel("expected S/N at the prediction")
    ax3.legend(fontsize=8, ncol=2, loc="lower right")
    ax3.set_title("(c) archival images covering the predicted position (DECam unless marked)", fontsize=10, loc="left")
    fig.savefig(out, dpi=110)


if __name__ == "__main__":
    main()
