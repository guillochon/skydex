"""Summary of the libration runs: per run, the fraction of clones whose 5:2 angle never circulates over the run,
the libration centre and amplitude (max |phi - centre|) of the nominal orbit and percentiles over the clones,
and the a, e, q ranges.

    python lib_summary.py <out.json> <run.npz> [<run.npz> ...]
"""
import json, sys
import numpy as np


def stats(f):
    d = np.load(f)
    p = np.radians(d["phi"].astype(float))
    c = np.angle(np.mean(np.exp(1j * p), axis=0))
    dev = np.degrees(np.abs((p - c + np.pi) % (2 * np.pi) - np.pi))
    amp = dev.max(axis=0)
    lib = amp < 179.0
    a, e = d["a"].astype(float), d["e"].astype(float)
    q = a * (1 - e)
    pc = lambda x: [float(v) for v in np.percentile(x[1:], [2.5, 16, 50, 84, 97.5])]
    return dict(file=f.split("/")[-1].split("\\")[-1], cov_scale=float(d["scale"]), n_clones=int(p.shape[1] - 1),
                t_myr=float(d["t_yr"][-1] / 1e6), output_step_yr=float(d["t_yr"][1] - d["t_yr"][0]),
                nominal=dict(librates=bool(lib[0]), centre_deg=float(np.degrees(c[0]) % 360), amplitude_deg=float(amp[0]),
                             a_min=float(a[:, 0].min()), a_max=float(a[:, 0].max()), q_min=float(q[:, 0].min())),
                clones_librating=int(lib[1:].sum()),
                clone_amplitude_pct_2p5_16_50_84_97p5=pc(amp),
                clone_centre_pct=pc(np.degrees(c) % 360),
                clone_a_min_pct=pc(a.min(axis=0)), clone_a_max_pct=pc(a.max(axis=0)),
                clone_q_min_pct=pc(q.min(axis=0)))


if __name__ == "__main__":
    out = [stats(f) for f in sys.argv[2:]]
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print(json.dumps(out, indent=1))
