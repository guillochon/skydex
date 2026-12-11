"""Accuracy check of the backward integration: integrate the nominal orbit back T kyr and forward again to t0
with integrator X; report the return error and the state at -T. python chk_rev.py X DT_DAYS T_KYR"""
import json, math, sys, time
import numpy as np, rebound
import orbit as O
X, DT, T = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
F = json.load(open("fit_all.json"))
st, t0 = np.array(F["state"]), F["t0_tdb_jd"]
ps = O.planet_states(t0); R = O.R_EQ2EC
sim = rebound.Simulation(); sim.G = O.GM_SUN
m_in = sum(O.MRAT[k] for k in ("mercury", "venus", "earth", "mars"))
pin = [np.array(ps[0][0])] + [np.array(ps[1 + i][0]) * O.MRAT[k] for i, k in enumerate(O.PLANETS[:4])]
vin = [np.array(ps[0][1])] + [np.array(ps[1 + i][1]) * O.MRAT[k] for i, k in enumerate(O.PLANETS[:4])]
M0 = 1 + m_in; p0, v0 = R @ (sum(pin) / M0), R @ (sum(vin) / M0)
sim.add(m=M0, x=p0[0], y=p0[1], z=p0[2], vx=v0[0], vy=v0[1], vz=v0[2])
for k in ("jupiter", "saturn", "uranus", "neptune"):
    i = O.PLANETS.index(k); p, v = R @ ps[1 + i][0], R @ ps[1 + i][1]
    sim.add(m=O.MRAT[k], x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
sim.N_active = sim.N; sim.testparticle_type = 0
p, v = R @ st[:3], R @ st[3:]
sim.add(x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
sim.integrator = X; sim.dt = -DT; sim.move_to_com()
x0 = np.array(sim.particles[5].xyz)
dmin, tmin = 9, 0
tt = time.time()
for t in np.arange(-1, -T * 1000 - 1, -1) * 365.25:          # 1-yr steps, closest approach to Uranus
    sim.integrate(t, exact_finish_time=0)
    d = np.linalg.norm(np.array(sim.particles[5].xyz) - np.array(sim.particles[3].xyz))
    if d < dmin: dmin, tmin = d, sim.t / 365.25e3
o = sim.particles[5].orbit(primary=sim.com())
print(X, DT, f"back {time.time()-tt:.0f}s  a(-T)={o.a:.4f}  closest Uranus {dmin:.4f} au at {tmin:.2f} kyr")
sim.dt = DT
sim.integrate(0.0, exact_finish_time=1)
print("return error (au):", np.linalg.norm(np.array(sim.particles[5].xyz) - x0))
