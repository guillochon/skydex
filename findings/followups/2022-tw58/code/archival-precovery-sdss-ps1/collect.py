"""Collect the new observations into new_obs.json.

SDSS 2007-12-19 (run 7243): the g, r, i detections (sdss_meas.json); sigma = centroid (+) local solution (+) 0.02"
for the drift-scan time convention (+-27 s at 2.6"/h).
PS1 per-night stacks (ps1_stack.json): accepted when the null-calibrated significance
z = (forced S/N - median null) / MAD(null) >= Z_MIN and at most 1 % of the 200 null positions reach the forced S/N.
The fitted S/N and its position error are inflated by the same MAD (the warps' resampled noise is correlated);
sigma = that (+) the Gaia local-solution error. Times: weighted mean mid-exposure (UTC).
"""
import json, math, sys
from astropy.time import Time

Z_MIN = float(sys.argv[1]) if len(sys.argv) > 1 else 3.5
TIME_SIG = 0.02
new = []
for m in json.load(open("sdss_meas.json")):
    if m["file"].split("-")[2] == "007243" and m["band"] in "gri" and m.get("snr", 0) >= 5:
        s = math.sqrt(m["sig_centroid"] ** 2 + m["sig_sol"] ** 2 + TIME_SIG ** 2)
        new.append(dict(utc=m["utc"], ra=m["ra"], dec=m["dec"], sig_ra=round(s, 3), sig_dec=round(s, 3), stn="645",
                        src=f"SDSS {m['band']}", band=m["band"], mag=m["mag"], snr=m["snr"],
                        remarks=f"SDSS run 7243 camcol 3 field 129 {m['band']}"))
acc, rej = [], []
stk = json.load(open("ps1_stack.json"))
for o in stk:
    z = (o["forced_snr"] - o["null_p50"]) / o["null_mad"] if o["null_mad"] > 0 else 0
    o["z_null"] = z
    ok = z >= Z_MIN and o["null_frac_ge"] <= 0.01 and "dE" in o
    (acc if ok else rej).append(o)
    if ok:
        s = math.sqrt((o["sig"] * o["null_mad"]) ** 2 + o["sol_sig"] ** 2)
        new.append(dict(utc=Time(o["mjd_mid"], format="mjd", scale="utc").isot, ra=o["ra"], dec=o["dec"],
                        sig_ra=round(s, 3), sig_dec=round(s, 3), stn="F51", src=f"PS1 {o['date'][:10]}",
                        band=o["bands"], mag=o["V_meas"], snr=z,
                        remarks=f"PS1 warp stack {o['n_exp']} exp {o['bands']}, null-calibrated S/N {z:.1f}"))
for o in stk:
    print(f"{o['date']} {o['bands']:3s} n={o['n_exp']} z_null {o['z_null']:5.2f} frac {o['null_frac_ge']:.3f} "
          f"{'ACCEPT' if o in acc else 'reject'}" + (f" off {o['dE']:+.2f} {o['dN']:+.2f} sig {math.sqrt((o['sig']*o['null_mad'])**2+o['sol_sig']**2):.2f}" if 'dE' in o else ""))
json.dump(new, open("new_obs.json", "w"), indent=1)
print(len(new), "new observations")
