"""python clones_summary.py out.json c0.json c1.json ..."""
import json, sys
import numpy as np
D = [json.load(open(f)) for f in sys.argv[2:]]; t = np.array(D[0]["t_yr"]); a, q, i = (np.concatenate([d[k] for d in D]) for k in "aqi")
o = dict(n=len(a), t_end_yr=float(t[-1]), step_yr=float(t[1] - t[0]))
for T in (1e7, t[-1]):
    m = t <= T * 1.0001; A = a[:, m]; s = np.ptp(A, 1)
    o[f"{T/1e6:.0f} Myr"] = dict(da_max_min=dict(min=float(s.min()), median=float(np.median(s)), max=float(s.max())), max_dev_from_start_median=float(np.median(np.abs(A - A[:, :1]).max(1))), n_da_dev_over_1p5=int((np.abs(A - A[:, :1]).max(1) > 1.5).sum()),
        a_range=[float(A.min()), float(A.max())], q_range=[float(q[:, m].min()), float(q[:, m].max())], i_range=[float(i[:, m].min()), float(i[:, m].max())], a_end_16_50_84=np.percentile(A[:, -1], [16, 50, 84]).tolist(), nominal=dict(a=[float(A[0].min()), float(A[0].max())], q=[float(q[0][m].min()), float(q[0][m].max())]))
json.dump(o, open(sys.argv[1], "w"), indent=1); print(json.dumps(o, indent=1))
