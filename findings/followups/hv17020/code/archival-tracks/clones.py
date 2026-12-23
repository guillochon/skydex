"""Long-term behaviour: nominal + clones from the fit covariance, Sun (+ inner planets' mass) and four giants, REBOUND WHFast-type
MERCURIUS.   python clones.py refit.json out.json SEED N MYR [STEP_DAYS]"""
import json, sys
import numpy as np, rebound
import nbody as NB, orbit as O
fit = json.load(open(sys.argv[1])); seed, n, T = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]) * 1e6
rng = np.random.default_rng(seed)
S = rng.multivariate_normal(fit["state"], fit["cov"], size=n)
if seed == 0: S[0] = fit["state"]
base = NB.make_sim(O.EPOCH); p = base.particles
R = np.array([[1, 0, 0], [0, 0.9174820620691818, 0.3977771559319137], [0, -0.3977771559319137, 0.9174820620691818]])
sim = rebound.Simulation(); sim.G = NB.GM_SUN
inner = [p[i] for i in range(5)]; M = sum(q.m for q in inner)
x = np.sum([[q.m * v for v in (q.x, q.y, q.z, q.vx, q.vy, q.vz)] for q in inner], 0) / M
def add(m, s): sim.add(m=m, **dict(zip(("x", "y", "z", "vx", "vy", "vz"), np.r_[R @ s[:3], R @ s[3:]])))
add(M, x)
for i in range(5, 9): add(p[i].m, np.array([p[i].x, p[i].y, p[i].z, p[i].vx, p[i].vy, p[i].vz]))
sim.N_active = 5
for s in S: add(0, s)
sim.move_to_com(); sim.integrator = "mercurius"; sim.dt = float(sys.argv[6]) if len(sys.argv) > 6 else 180.0; sim.testparticle_type = 0
mu = NB.GM_SUN * sum(sim.particles[i].m for i in range(5))
def el():
    # barycentric elements
    q = np.array([[sim.particles[i].m, *sim.particles[i].xyz, *sim.particles[i].vxyz] for i in range(sim.N)])
    b = (q[:5, :1] * q[:5, 1:]).sum(0) / q[:5, 0].sum(); X = q[5:, 1:] - b
    r = np.linalg.norm(X[:, :3], axis=1); v2 = (X[:, 3:] ** 2).sum(1); a = 1 / (2 / r - v2 / mu)
    h = np.cross(X[:, :3], X[:, 3:]); h2 = (h ** 2).sum(1); e = np.sqrt(np.maximum(0, 1 - h2 / mu / a)); return a, a * (1 - e), np.degrees(np.arccos(h[:, 2] / np.sqrt(h2)))
t = np.linspace(0, T, 401); A = []
for k in t:
    sim.integrate(k * 365.25, exact_finish_time=0); A.append(el())
A = np.array(A)                       # time, (a, q, i), clone
json.dump(dict(t_yr=t.tolist(), a=A[:, 0].T.tolist(), q=A[:, 1].T.tolist(), i=A[:, 2].T.tolist()), open(sys.argv[2], "w"))
a, q = A[:, 0], A[:, 1]
print("da max-min: median %.1f range %.1f-%.1f | q range %.2f-%.2f | a range %.0f-%.0f" % (np.median(np.ptp(a, 0)), np.ptp(a, 0).min(), np.ptp(a, 0).max(), q.min(), q.max(), a.min(), a.max()))
