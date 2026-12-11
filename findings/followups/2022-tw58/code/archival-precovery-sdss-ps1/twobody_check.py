"""Is a two-body (Kepler) propagation accurate enough at 62-71 au over 2007-2026? Compare with N-body.
Two-body: barycentric Kepler with GM = Sun + all planets. Same initial state at t0 = 2026-01-06."""
import sys, math
import numpy as np
import rebound
from astropy.time import Time
import orbitlib as O

f = np.load(sys.argv[1]); st, t0 = f["state"], float(f["t0"])
for date in ("2007-12-19", "2010-01-01", "2012-01-31", "2016-01-01"):
    t = Time(date)
    tu = Time([t.jd], format="jd", scale="utc")
    ob = O.observer_bary(tu, "500")
    uv, _, _ = O.predict(st[None], t0, tu, ob)
    ra1, de1 = O.radec(uv[0, 0])
    sim = rebound.Simulation(); sim.G = 1.0
    sim.add(m=sum(O.GM.values()))
    sim.add(x=st[0], y=st[1], z=st[2], vx=st[3], vy=st[4], vz=st[5])
    sim.t = t0
    tt = tu.tdb.jd[0]
    for _ in range(3):
        sim.integrate(tt); p = np.array(sim.particles[1].xyz)
        tt = tu.tdb.jd[0] - np.linalg.norm(p - ob[0]) / O.C_AU_DAY
    d = p - ob[0]; ra2, de2 = O.radec(d / np.linalg.norm(d))
    e, n = O.tangent_offsets(ra2, de2, ra1, de1)
    print(f"{date}: two-body minus N-body {float(e):+.2f}\" E {float(n):+.2f}\" N")
