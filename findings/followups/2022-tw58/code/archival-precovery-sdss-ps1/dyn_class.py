"""Dynamical class (Gladman, Marsden & VanLaerhoven 2008 scheme): integrate the nominal orbit and clones drawn from
the fit covariance for 10 Myr forward with the Sun (inner planets' masses added) and the four giant planets
(WHFast, dt = 0.25 yr, barycentric start). Scattering if a varies by >= 1.5 % in 10 Myr; resonant if a
resonant angle librates; otherwise detached (q > ~37 au) . Mean-motion resonances with Neptune near a are tested:
phi = p*lambda - q*lambda_N - (p-q)*varpi.
    python dyn_class.py FIT.npz NCLONE -> dyn_class.json
"""
import json, math, sys
import numpy as np
import rebound
from astropy.time import Time
import orbitlib as O

fit = np.load(sys.argv[1]); ncl = int(sys.argv[2])
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:  # noqa
    pass
st, cov, t0 = fit["state"], fit["cov"], float(fit["t0"])
rng = np.random.default_rng(11)
tests = np.r_[st[None], rng.multivariate_normal(st, cov, ncl)]
sim = rebound.Simulation(); sim.G = 1.0
tt = Time(t0, format="jd", scale="tdb")
inner = sum(O.GM[b] for b in ("mercury", "venus", "earth", "mars"))
# Sun + inner planets as one body at the barycentre of those five bodies
ms, ps, vs = [], [], []
for b in ("sun", "mercury", "venus", "earth", "mars"):
    p, v = O.bary_body(b, tt); ms.append(O.GM[b]); ps.append(p); vs.append(v)
ms = np.array(ms); P_ = (ms[:, None] * np.array(ps)).sum(0) / ms.sum(); V_ = (ms[:, None] * np.array(vs)).sum(0) / ms.sum()
sim.add(m=ms.sum(), x=P_[0], y=P_[1], z=P_[2], vx=V_[0], vy=V_[1], vz=V_[2])
for b in ("jupiter", "saturn", "uranus", "neptune"):
    p, v = O.bary_body(b, tt)
    sim.add(m=O.GM[b], x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
sim.N_active = 5
for s in tests:
    sim.add(x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
sim.move_to_com()
sim.integrator = "whfast"; sim.dt = 0.25 * 365.25
eps = math.radians(23.43927944)
NOUT = 2000
T = float(sys.argv[3]) * 365.25 if len(sys.argv) > 3 else 10e6 * 365.25
res_list = [(p, q) for q in range(1, 6) for p in range(q + 1, 12 * q) if math.gcd(p, q) == 1
            and abs(30.11 * (p / q) ** (2 / 3) - float(np.linalg.norm(st[:3])) * 0 - 116.8) < 2.5]
A = np.zeros((NOUT, len(tests))); E = np.zeros_like(A); Q = np.zeros_like(A)
PHI = {r: np.zeros((NOUT, len(tests))) for r in res_list}
R = np.array([[1, 0, 0], [0, math.cos(eps), math.sin(eps)], [0, -math.sin(eps), math.cos(eps)]])


def ecl_orbit(p, prim):
    # orbit about the central body, in ecliptic orientation (rotate the relative state)
    r = R @ (np.array(p.xyz) - np.array(prim.xyz)); v = R @ (np.array(p.vxyz) - np.array(prim.vxyz))
    s2 = rebound.Simulation(); s2.G = 1.0
    s2.add(m=prim.m); s2.add(x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    return s2.particles[1].orbit(primary=s2.particles[0])


for k, t in enumerate(np.linspace(0, T, NOUT)):
    sim.integrate(t)
    com = sim.com()
    oN = ecl_orbit(sim.particles[4], sim.particles[0])
    for j in range(len(tests)):
        # barycentric elements for a (Gladman uses barycentric), with mass of Sun + planets
        p = sim.particles[5 + j]
        r = R @ (np.array(p.xyz) - np.array(com.xyz)); v = R @ (np.array(p.vxyz) - np.array(com.vxyz))
        mu = sum(sim.particles[i].m for i in range(5))
        rn = np.linalg.norm(r); a = 1 / (2 / rn - v @ v / mu)
        h = np.cross(r, v); ev = np.cross(v, h) / mu - r / rn
        A[k, j] = a; E[k, j] = np.linalg.norm(ev); Q[k, j] = a * (1 - E[k, j])
        o = ecl_orbit(p, sim.particles[0])
        for (pp, qq) in res_list:
            PHI[(pp, qq)][k, j] = (pp * o.l - qq * oN.l - (pp - qq) * o.pomega) % (2 * math.pi)
    if k % 200 == 0:
        print(f"{t/365.25/1e6:5.2f} Myr  a_nom {A[k,0]:.2f}", flush=True)
out = dict(n_clones=ncl, years=(np.linspace(0, T, NOUT) / 365.25).tolist())
da = (A.max(0) - A.min(0)) / A[0]
out["a0"] = A[0].tolist(); out["da_frac"] = da.tolist()
out["a_min"] = A.min(0).tolist(); out["a_max"] = A.max(0).tolist(); out["q_min"] = Q.min(0).tolist(); out["q_max"] = Q.max(0).tolist()
out["scattering"] = [bool(x >= 0.015) for x in da]
lib = {}
for r, ph in PHI.items():
    # libration: the angle never covers the whole circle in the last 5 Myr -> report the max gap-free range
    rr = []
    for j in range(len(tests)):
        x = np.sort(ph[NOUT // 2:, j]); gaps = np.diff(np.r_[x, x[0] + 2 * math.pi]); rr.append(float(2 * math.pi - gaps.max()))
    lib[f"{r[0]}:{r[1]}"] = dict(a_res=30.11 * (r[0] / r[1]) ** (2 / 3), angle_range_deg=[math.degrees(x) for x in rr],
                                 librating=[x < math.radians(340) for x in rr])
out["resonances"] = lib
TAG = sys.argv[4] if len(sys.argv) > 4 else ""
np.savez(f"dyn_class{TAG}_series.npz", A=A, E=E, Q=Q, **{f"phi_{k[0]}_{k[1]}": v for k, v in PHI.items()})
json.dump(out, open(f"dyn_class{TAG}.json", "w"), indent=1)
print("da/a nominal", da[0], "max", da.max(), "scattering fraction", np.mean(da >= 0.015))
for k, v in lib.items():
    print(k, f"a_res {v['a_res']:.2f}", "librating fraction", np.mean(v["librating"]))
