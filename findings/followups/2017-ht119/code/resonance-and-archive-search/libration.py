"""5:2 resonance test for 2017 HT119: integrate the nominal orbit and covariance clones for T_MYR with the Sun
(inner planets' mass folded in) and the four giant planets (WHFast, ecliptic J2000, heliocentric elements),
and follow phi = 5 lambda - 2 lambda_N - 3 varpi.

    python libration.py <fit.npz> <out.npz> <n_clones> <t_myr> [cov_scale]
A clone librates if phi never circulates: its range stays inside (0, 360) about the libration centre over the
whole run; reported per clone with the libration centre, amplitude and the a range.
"""
import os, sys, time
import numpy as np
import rebound
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb

DT_DAYS = 120.0
OUT_YR = 250.0


def helio_elements(x, v, mu):
    r = np.linalg.norm(x, axis=1)
    v2 = np.sum(v * v, axis=1)
    h = np.cross(x, v)
    hn = np.linalg.norm(h, axis=1)
    a = 1 / (2 / r - v2 / mu)
    evec = np.cross(v, h) / mu - x / r[:, None]
    e = np.linalg.norm(evec, axis=1)
    inc = np.arccos(np.clip(h[:, 2] / hn, -1, 1))
    node = np.arctan2(h[:, 0], -h[:, 1])
    nvec = np.stack([np.cos(node), np.sin(node), np.zeros_like(node)], 1)
    # argument of perihelion
    cosw = np.sum(nvec * evec, 1) / e
    w = np.arccos(np.clip(cosw, -1, 1))
    w = np.where(evec[:, 2] < 0, 2 * np.pi - w, w)
    cosf = np.sum(evec * x, 1) / (e * r)
    f = np.arccos(np.clip(cosf, -1, 1))
    f = np.where(np.sum(x * v, 1) < 0, 2 * np.pi - f, f)
    E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2))
    M = E - e * np.sin(E)
    varpi = (node + w) % (2 * np.pi)
    lam = (varpi + M) % (2 * np.pi)
    return a, e, np.degrees(inc), lam, varpi


def main():
    fit, out, n, tmyr = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
    scale = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    d = np.load(fit)
    rng = np.random.default_rng(52)
    states = np.vstack([d["state"], rng.multivariate_normal(d["state"], d["cov"] * scale ** 2, n)])
    t0 = float(d["t0"])
    sim, nm = orb.make_sim(t0, states, integrator="whfast",
                           planets=["sun", "jupiter", "saturn", "uranus", "neptune"])
    eps = np.radians(84381.448 / 3600)
    R = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    for p in sim.particles:
        x, v = R @ np.array(p.xyz), R @ np.array(p.vxyz)
        p.x, p.y, p.z = x
        p.vx, p.vy, p.vz = v
    sim.move_to_com()
    sim.dt = DT_DAYS
    try:
        sim.integrator.safe_mode = 0
    except Exception:  # noqa: BLE001
        pass
    mu = sim.G * sim.particles[0].m
    times = t0 + np.arange(0, tmyr * 1e6 * 365.25 + 1, OUT_YR * 365.25)
    N = sim.N
    phi = np.zeros((len(times), len(states)), np.float32)
    A = np.zeros((len(times), len(states)), np.float32)
    E = np.zeros((len(times), len(states)), np.float32)
    xyz = np.zeros((N, 3))
    vxyz = np.zeros((N, 3))
    tic = time.time()
    for k, t in enumerate(times):
        sim.integrate(t, exact_finish_time=0)
        sim.serialize_particle_data(xyz=xyz, vxvyvz=vxyz)
        xs, vs = xyz - xyz[0], vxyz - vxyz[0]
        aN, _, _, lamN, _ = helio_elements(xs[nm - 1:nm], vs[nm - 1:nm], mu + sim.particles[nm - 1].m)
        a, e, i, lam, varpi = helio_elements(xs[nm:], vs[nm:], mu)
        phi[k] = np.degrees((5 * lam - 2 * lamN[0] - 3 * varpi) % (2 * np.pi))
        A[k], E[k] = a, e
        if k % 4000 == 0:
            print(f"{(t - t0) / 365.25 / 1e6:.2f} Myr, {time.time() - tic:.0f} s", flush=True)
    np.savez_compressed(out, t_yr=(times - t0) / 365.25, phi=phi, a=A, e=E, scale=scale)
    # classification
    res = []
    for j in range(len(states)):
        p = phi[:, j].astype(float)
        c = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(p))))) % 360
        dev = (p - c + 180) % 360 - 180
        amp = float(np.max(np.abs(dev)))
        res.append((amp < 179.0, c, amp, float(A[:, j].min()), float(A[:, j].max())))
    lib = np.array([r[0] for r in res])
    print(f"nominal: librating={res[0][0]} centre {res[0][1]:.1f} amplitude {res[0][2]:.1f} "
          f"a {res[0][3]:.2f}-{res[0][4]:.2f}")
    print(f"clones librating for the full {tmyr} Myr: {lib[1:].sum()} / {len(lib) - 1}")
    amps = np.array([r[2] for r in res[1:]])
    print(f"amplitude percentiles 16/50/84: {np.percentile(amps, [16, 50, 84])}")


if __name__ == "__main__":
    main()
