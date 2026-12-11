"""KiDS DR5 coadd cutouts (ESO SODA) at ELS25A's predicted place, with the times of each coadd's exposures.

For every coadd: the progenitor raw exposures (ESO datalink #progenitor) give the exposure start times; mid-exposure =
start + EXPTIME/2 (EXPTIME from the ESO raw-frame metadata). The predicted place (VST, MPC 309, topocentric) at each
mid-exposure and at their mean is stored. Cutouts (science + weight) are written to DATA_DIR (not committed).

python kids_cutouts.py TRACK.npz DATA_DIR OUT.json
"""
import io, json, math, re, sys, time
from pathlib import Path
import numpy as np
import requests
sys.path.insert(0, str(Path(__file__).resolve().parent))
from els_track import NTrack
from astropy.time import Time

COADDS = {   # ESO dp_id of the KiDS DR5 coadd -> label (from the ESO ObsCore query at the predicted places)
    "ADP.2024-12-16T08:21:02.596": "KiDS_DR5.0_29.6_-29.2_g",
    "ADP.2024-12-16T08:21:02.600": "KiDS_DR5.0_29.6_-29.2_r",
    "ADP.2024-12-16T08:21:00.633": "KiDS_DR5.0_29.9_-30.2_i2",
    "ADP.2024-12-16T08:21:02.032": "KiDS_DR5.0_30.3_-31.2_i2",
    "ADP.2024-12-16T08:21:03.655": "KiDS_DR5.0_26.8_-31.2_i2",
}
TAP = "https://archive.eso.org/tap_obs/sync"
SODA = "https://dataportal.eso.org/dataPortal/soda/sync"
UA = {"User-Agent": "precovery-research-script"}
RADIUS = 0.025   # deg


def get(url, **kw):
    for k in range(4):
        try:
            r = requests.get(url, headers=UA, timeout=600, **kw)
            if r.status_code == 200:
                return r
            print("HTTP", r.status_code, url[:100], r.text[:200])
        except Exception as e:
            print("retry", e)
        time.sleep(10 * (k + 1))
    raise RuntimeError(url)


def progenitors(dp):
    t = get(f"https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?{dp}").text
    prog = re.findall(r"file/(OMEGA\.[0-9T:\-\.]+)\]\]></TD>\s*<TD />\s*<TD />\s*<TD>#progenitor", t)
    aux = dict(re.findall(r"file/(ADP\.[0-9T:\-\.]+)\]\]></TD>\s*<TD />\s*<TD />\s*<TD>#auxiliary</TD>\s*<TD>[^<]*</TD>\s*<TD>[^<]*</TD>\s*<TD>\d+</TD>\s*<TD>([^<]+)</TD>", t))
    return prog, aux


def raw_meta(ids):
    q = ("SELECT dp_id, exposure, mjd_obs, filter_path, ra, dec FROM dbo.raw WHERE dp_id IN ("
         + ",".join(f"'{i}'" for i in ids) + ")")
    r = get(TAP, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="json", QUERY=q))
    j = r.json()
    cols = [c["name"] for c in j["metadata"]]
    return [dict(zip(cols, row)) for row in j["data"]]


def main(track, data_dir, out):
    tr = NTrack(track, stn="309")
    D = Path(data_dir)
    D.mkdir(parents=True, exist_ok=True)
    res = []
    for dp, label in COADDS.items():
        prog, aux = progenitors(dp)
        meta = sorted(raw_meta(prog), key=lambda m: m["mjd_obs"])
        mids = np.array([m["mjd_obs"] + m["exposure"] / 2 / 86400 for m in meta])
        tmean = float(mids.mean())
        u = tr.clones(np.r_[mids, tmean], 300)
        ra = np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360
        dec = np.degrees(np.arcsin(u[..., 2]))
        V = float(tr.vmag(tmean)[0])
        e = ((ra[:, -1] - ra[0, -1] + 180) % 360 - 180) * math.cos(math.radians(dec[0, -1])) * 3600
        n = (dec[:, -1] - dec[0, -1]) * 3600
        sig = np.sqrt(np.linalg.eigvalsh(np.cov(np.stack([e[1:], n[1:]]))))
        rec = dict(dp_id=dp, label=label, exposures=[dict(dp_id=m["dp_id"], mjd_start=m["mjd_obs"], exptime=m["exposure"],
                                                         mjd_mid=float(t), ra=float(a), dec=float(d))
                                                    for m, t, a, d in zip(meta, mids, ra[0, :-1], dec[0, :-1])],
                   mjd_mean=tmean, utc_mean=Time(tmean, format="mjd", scale="utc").isot, ra=float(ra[0, -1]), dec=float(dec[0, -1]),
                   sig_major=float(sig[1]), sig_minor=float(sig[0]), V=V)
        for kind, did in (("sci", dp),):          # the weight maps have no SODA cutout (HTTP 204)
            f = D / f"{label}_{kind}.fits"
            if not f.exists():
                r = get(SODA, params=dict(ID=f"ivo://eso.org/ID?{did}", CIRCLE=f"{rec['ra']:.6f} {rec['dec']:.6f} {RADIUS}"))
                f.write_bytes(r.content)
            rec[kind] = str(f)
        res.append(rec)
        print(label, len(meta), "exposures", rec["utc_mean"], f"{rec['ra']:.5f} {rec['dec']:.5f} V={V:.2f} sig={sig[1]:.2f}\"")
    Path(out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
