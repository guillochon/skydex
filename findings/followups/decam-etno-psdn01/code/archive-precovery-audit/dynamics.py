"""Long-term a and q of PSDN01 clones: REBOUND WHFast (Jacobi), Sun with the terrestrial planets' masses added + the four
giant planets (DE440s states at the fit epoch), test particles = nominal + N clones drawn from the fit covariance
(scaled by chi2/dof if > 1). Barycentric a, e, q sampled every OUT_YR.

Gladman et al. (2008) test: a particle is 'scattering' if its a varies by > 1.5 % within 10 Myr.

    python dynamics.py FIT.json OUT.npz N_CLONES T_MYR
"""
import json, math, sys, time
from pathlib import Path

import numpy as np
import rebound

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbitlib as O

fit = json.load(open(sys.argv[1]))
ncl, tmyr = int(sys.argv[3]), float(sys.argv[4])
x = np.array(fit["state"]); cov = np.array(fit["cov"]) * max(1.0, fit["chi2"] / fit["dof"])
rng = np.random.default_rng(10)
states = np.vstack([x, rng.multivariate_normal(x, cov, ncl)])
pl = O.planets_at(O.EPOCH)
sim = rebound.Simulation()
sim.G = O.K2                         # au, day, solar masses
sun_m = sum(m for (name, m) in O.BODIES[:5])
names = [b[0] for b in O.BODIES]
# Sun carries the inner planets' mass, placed at the inner system's barycentre
inner = [i for i, n in enumerate(names) if n in ("sun", "mercury", "venus", "earth", "mars")]
mi = np.array([O.BODIES[i][1] for i in inner])
p_in = sum(pl[i][1] * O.BODIES[i][1] for i in inner) / mi.sum()
v_in = sum(pl[i][2] * O.BODIES[i][1] for i in inner) / mi.sum()
sim.add(m=float(mi.sum()), x=p_in[0], y=p_in[1], z=p_in[2], vx=v_in[0], vy=v_in[1], vz=v_in[2])
for n in ("jupiter", "saturn", "uranus", "neptune"):
    i = names.index(n)
    sim.add(m=O.BODIES[i][1], x=pl[i][1][0], y=pl[i][1][1], z=pl[i][1][2], vx=pl[i][2][0], vy=pl[i][2][1], vz=pl[i][2][2])
sim.N_active = 5
for s in states:
    sim.add(m=0.0, x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
sim.integrator = "whfast"
sim.dt = 0.5 * 365.25 / 1.0 * 0.4     # 0.2 yr (~1/60 of Jupiter's period)
sim.move_to_com()
OUT_YR = 2000.0
n_out = int(tmyr * 1e6 / OUT_YR) + 1
A = np.zeros((n_out, len(states))); Q = np.zeros_like(A); E = np.zeros_like(A); INC = np.zeros_like(A)
t0 = time.time()
mu = sim.G * sum(sim.particles[j].m for j in range(5))
xyz = np.zeros((sim.N, 3)); vv = np.zeros((sim.N, 3))
for k in range(n_out):
    sim.integrate(sim.t + (OUT_YR * 365.25 if k else 0.0), exact_finish_time=0)
    sim.serialize_particle_data(xyz=xyz, vxvyvz=vv)
    com = sim.com()
    r = xyz[5:] - np.array([com.x, com.y, com.z]); v = vv[5:] - np.array([com.vx, com.vy, com.vz])
    rn = np.linalg.norm(r, axis=1); v2 = np.sum(v * v, 1)
    a = 1 / (2 / rn - v2 / mu)
    h = np.cross(r, v)
    ev = np.cross(v, h) / mu - r / rn[:, None]
    e = np.linalg.norm(ev, axis=1)
    A[k], E[k], Q[k] = a, e, a * (1 - e)
    INC[k] = np.degrees(np.arccos(np.clip((O.R_EQ2ECL @ h.T)[2] / np.linalg.norm(h, axis=1), -1, 1)))
    if k % 500 == 0:
        print(f"{k * OUT_YR / 1e6:.2f} Myr, {time.time() - t0:.0f} s, nominal a {a[0]:.1f} q {Q[k, 0]:.2f}", flush=True)
np.savez_compressed(sys.argv[2], t_yr=np.arange(n_out) * OUT_YR, a=A, q=Q, e=E, inc=INC)
a0 = A[0]
i10 = int(10e6 / OUT_YR) + 1
dev10 = np.max(np.abs(A[:i10] - a0) / a0, 0)
devall = np.max(np.abs(A - a0) / a0, 0)
res = dict(n=len(states), t_myr=tmyr, a0_nominal=float(a0[0]), q0_nominal=float(Q[0, 0]),
           frac_scattering_10myr=float(np.mean(dev10 > 0.015)), median_max_da_10myr=float(np.median(dev10)),
           median_max_da_all=float(np.median(devall)),
           final_a_p16_50_84=np.percentile(A[-1], [16, 50, 84]).tolist(),
           q_min=float(Q.min()), q_max=float(Q.max()), q_p5_95_all=np.percentile(Q, [5, 95]).tolist(),
           n_q_below_33=int(np.sum(Q.min(0) < 33.0)), n_unbound=int(np.sum(~np.isfinite(A[-1]) | (A[-1] < 0) | (A[-1] > 1e5))))
Path(sys.argv[2]).with_suffix(".json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
