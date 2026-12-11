"""Fit the MPC-held astrometry (22 points, 2022-2026) and save the state and covariance."""
import json, math, sys
import numpy as np
from astropy.time import Time
import orbitlib as O

d = json.load(open("mpc_obs.json"))[0]["ADES_DF"]
t = Time([r["obstime"].rstrip("Z") for r in d], scale="utc")
ra = np.array([float(r["ra"]) for r in d]); dec = np.array([float(r["dec"]) for r in d])
sig = np.array([[float(r["rmsra"]), float(r["rmsdec"])] for r in d])
stn = [r["stn"] for r in d]
obs = np.concatenate([O.observer_bary(t[[i]], s) for i, s in enumerate(stn)])

# initial state from the skydex barycentric elements (ecliptic J2000), epoch 2461043.64532 TDB
el = dict(a=116.80003, e=0.65905, i=35.89283, node=232.80435, peri=345.35402, M=342.09373)
t0 = 2461043.5
mu = sum(O.GM.values())
import rebound
sim = rebound.Simulation(); sim.G = 1.0
sim.add(m=mu)
sim.add(a=el["a"], e=el["e"], inc=math.radians(el["i"]), Omega=math.radians(el["node"]),
        omega=math.radians(el["peri"]), M=math.radians(el["M"]), primary=sim.particles[0])
p = sim.particles[1]
eps = math.radians(23.43927944)
R = np.array([[1, 0, 0], [0, math.cos(eps), -math.sin(eps)], [0, math.sin(eps), math.cos(eps)]])
st0 = np.r_[R @ np.array(p.xyz), R @ np.array(p.vxyz)]

st, cov, e, n, chi2 = O.fit(st0, t0, t, obs, ra, dec, sig)
print(f"chi2 {chi2:.2f} for {2*len(ra)} - 6 dof; rms {math.sqrt(np.mean(e**2+n**2)):.3f}\"")
for i in range(len(ra)):
    print(t[i].isot[:19], stn[i], f"{e[i]:+.3f} {n[i]:+.3f}")
el = O.helio_elements(st, t0)
print(el)
np.savez("fit_mpc.npz", state=st, cov=cov, t0=t0)
