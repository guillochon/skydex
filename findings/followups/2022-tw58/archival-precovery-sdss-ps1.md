---
parent: 2022-tw58
id: archival-precovery-sdss-ps1
title: No archive images of 2022 TW58 before 2007; four more Pan-STARRS1 nights confirm the orbit
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "No public archive covers 2022 TW58 before SDSS on 2007-12-19. Four new PS1 stacked nights (2011-2014) and a fresh SDSS measurement fit the orbit at 0.11 arcsec or better: a = 116.8003 ± 0.0062 au, q = 39.8226 ± 0.0005 au. It is detached, with a possible 23:3 resonance."
evidence:
  - label: Archives searched
    value: "CADC SSOIS (all archives, 1990-2026), NOIRLab Astro Data Archive (37,420 records, 1990-2022) and ESO raw frames. Nothing holds the position before 2007; CFHT and Subaru never imaged it."
  - label: New positions
    value: "Pan-STARRS1 stacks on 2011-01-23, 2012-01-14, 2013-01-21 and 2014-03-21, plus an independent SDSS r and i measurement on 2007-12-19. Residuals 0.009-0.112 arcsec."
  - label: Orbit (barycentric)
    value: "a 116.8003 ± 0.0062 au, e 0.659054 ± 0.000018, q 39.8226 ± 0.0005 au; chi2 44.8 for 50 dof over 28 positions"
  - label: Dynamical class
    value: "Not scattering: a varies by at most 0.35% over 10 Myr in 25 orbits. The 23:3 Neptune resonant angle stays bounded in all 25."
  - label: MPC
    value: "A draft ADES file of the six positions is attached. Nothing was submitted to the MPC."
reproduce:
  command: bash findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/run_all.sh
  files:
    - path: findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/run_all.sh
      label: Every step in order
    - path: findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/orbitlib.py
      label: N-body orbit fit (Sun and eight planets, REBOUND IAS15)
    - path: findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/new_obs.json
      label: The six new positions
    - path: findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/refit_final.json
      label: Fits with and without the archival positions, with residuals
    - path: findings/followups/2022-tw58/code/archival-precovery-sdss-ps1/2022tw58_precovery_ades.psv
      label: Draft ADES file (not submitted)
  data_inputs: "MPC observations API, CADC SSOIS, NOIRLab and ESO archive queries, SDSS DR17 frames, PS1 DR2 warps, stacks and mean catalog (MAST), Gaia DR3 (ESA TAP)"
---

## Findings

We searched every public archive we could query for images of 2022 TW58 taken before 2022. We wanted to extend the arc before 2007 and to fill the gap between 2007 and 2022. **No archive holds the position before the SDSS images of 2007-12-19.** Pan-STARRS1 detects the object on four nights from 2011 to 2014, after stacking each night's exposures. These nights and an independent SDSS measurement fit the orbit of the original finding, so they confirm it. They do not tighten it much: the SDSS night already fixes a to ±0.006 au. [Original Skydex finding](https://skydex.org/2022-tw58)

![SDSS and PS1 stamps, residuals and position uncertainty](https://raw.githubusercontent.com/guillochon/skydex/followup-2022-tw58-precovery/findings/followups/2022-tw58/assets/archival-precovery-sdss-ps1/precovery.png)

Top row: the SDSS frames and PS1 nightly stacks, each centred on the predicted position. Lower left: residuals of all 28 positions from the combined fit. Lower right: the predicted 1σ sky position error by year, from the 22 MPC-held positions alone (grey) and with the archival positions added (black).

### Where the archives looked

- **SSOIS** lists every image that holds the predicted position from 1990 to 2026 (`ssois_images.csv`). Before the 2022 DECam images, it lists SDSS (2007-2008), PS1 (2010-2014), VISTA (2011), WISE (2010, 2014), SkyMapper (2014-2018), ZTF (2018-2019), ALMA and NEOSSat. It lists nothing from CFHT or Subaru.
- **NOIRLab:** none of the 37,420 records in the box RA 104-126°, Dec −19.5° to −6° from 1990 to 2022-09 holds the predicted position. The records include Mosaic and pre-2022 DECam. **ESO:** only 24 VISTA J and Ks frames of 15 s on 2011-10-21 hold it. They are far too shallow for an object at V ≈ 22.4.
- The object is V ≈ 22.3-22.5 in 2007-2014. WISE, ZTF and SkyMapper single exposures do not reach that depth.
- **SDSS runs not used:**
  - 2007-12-06 (run 7220): the predicted position falls in the gap between camcols 2 and 3.
  - 2008-01-01 (run 7265): the object lies 3 arcsec from a G = 19 star in 2-arcsec seeing. A two-source fit could not separate them reliably.

### New positions

Errors are 1σ per coordinate. Residuals (east, north) are from the combined fit. All positions are against Gaia DR3 stars moved to the epoch.

| UTC (mid-exposure) | Archive | RA (°) | Dec (°) | σ (″) | Residual (″) | Detection |
|---|---|---|---|---|---|---|
| 2007-12-19 10:10:43.37 | SDSS r, run 7243 | 114.006593 | −12.586674 | 0.085 | −0.012, −0.012 | S/N 7.8, r 22.32 |
| 2007-12-19 10:11:55.09 | SDSS i, run 7243 | 114.006579 | −12.586677 | 0.073 | −0.026, −0.015 | S/N 7.8, i 22.05 |
| 2011-01-23 08:33:31.62 | PS1, 4 i exposures | 115.238719 | −13.356835 | 0.121 | −0.026, +0.089 | z = 5.2 |
| 2012-01-14 08:48:05.66 | PS1, 4 i and r exposures | 115.941034 | −13.638300 | 0.164 | +0.021, +0.009 | z = 4.3 |
| 2013-01-21 09:59:20.58 | PS1, 2 i exposures | 116.428086 | −13.890549 | 0.102 | +0.096, −0.022 | z = 4.9 |
| 2014-03-21 06:40:12.33 | PS1, 2 g exposures | 116.438462 | −13.826255 | 0.159 | +0.032, −0.112 | z = 3.9 |

How the PS1 nights were measured:

- In each PS1 exposure we subtracted the sky cell's stack from the warp. We then added that night's exposures, aligned on the predicted position, weighting each by its inverse variance.
- The PS1 noise is correlated between pixels, so we calibrated each night against 200 random positions in the same stack. **z** is the object's signal relative to those positions.
- We kept a night only if z ≥ 3.5 and at most 1% of the random positions were as bright.
- That cut removed 2012-01-31, the PS1 night of the original finding. The source there sits 0.16 arcsec from the prediction, but the stack's noise is poor: 3.5% of the random positions were as bright.
- In 118 of the 180 listed warps, the predicted position fell outside the image.

### Checks

- **Hold-outs:**
  - Fitted to the MPC data and PS1 alone, the orbit puts the SDSS positions within 0.08 arcsec east and 0.02 arcsec north. The predicted 1σ there is 0.11 × 0.07 arcsec.
  - Fitted to the MPC data and SDSS, it predicts all four PS1 nights within 0.12 arcsec. Their measurement errors are 0.10-0.16 arcsec.
- **Chance coincidence:** the SDSS search strip covers 17.6 square arcsec. Peaks passing the same detection cut occur 0.0028 times per square arcsec in the same frame. About 0.05 unrelated sources are therefore expected in the strip.
- **Not a fixed star:** PS1 stacks of 2010-2014 show nothing at the SDSS position, with S/N 0.1 in r and −1.5 in i. A fixed source as bright as the SDSS object would give S/N 9.9 and 10.9.
- **Catalog check:** PS1 DR2 has 277,276 rarely detected objects along the 2010-2014 path. None lies inside the 4σ prediction ellipse. The object is fainter than PS1's single-exposure limit, so only the stacks show it.
- **N-body versus two-body:** a two-body orbit drifts 0.02-0.06 arcsec from the N-body one over 2007-2016. All fits here use N-body.

### Orbit

Barycentric osculating elements at JD 2461043.5 TDB. The 1σ values come from 2,000 covariance draws (`refit_final.json`, `subset_fits.json`).

| Data | Positions | a (au) | e | q (au) |
|---|---|---|---|---|
| MPC orbit today (heliocentric) | 22 | 118.24 ± 2.65 | 0.6616 ± 0.0094 | 40.02 ± 0.22 |
| MPC-held data, our N-body fit | 22 | 116.920 ± 0.155 | 0.65949 ± 0.00056 | 39.813 ± 0.013 |
| MPC + PS1 (this work) | 26 | 116.8028 ± 0.0076 | 0.659062 ± 0.000024 | 39.8225 ± 0.0006 |
| MPC + SDSS (this work) | 24 | 116.8001 ± 0.0062 | 0.659053 ± 0.000018 | 39.8226 ± 0.0005 |
| **MPC + SDSS + PS1** | **28** | **116.8003 ± 0.0062** | **0.659054 ± 0.000018** | **39.8226 ± 0.0005** |

- The heliocentric elements of the combined fit are a = 117.848 ± 0.006 au, e = 0.66041 ± 0.00002 and q = 40.0203 ± 0.0005 au.
- The original finding gives a = 116.800 ± 0.007 au from the same SDSS night and PS1 2012-01-31. The new orbit agrees, with a slightly smaller error.
- The MPC holds only the 22 DECam and Rubin positions. Its orbit is still a = 118.24 ± 2.65 au. The SDSS and PS1 positions would cut the 2030 position error from 0.55 to 0.04 arcsec.

### Dynamical class

We integrated the best orbit and 24 covariance clones for 10 Myr with REBOUND WHFast, including the four giant planets.

- **Not scattering:** a stays within 116.57-116.98 au. Its largest change is 0.35%, below the 1.5% scattering threshold of Gladman et al. (2008).
- q drifts from 39.82 to 39.43 au over the 10 Myr, so the orbit stays well clear of Neptune.
- **Possible 23:3 resonance:** the 23:3 resonant angle with Neptune stays bounded in all 25 orbits. It is centred near 183°, and its range over the last 5 Myr is 167-235° depending on the orbit.
- With the MPC-only orbit, the angle stays bounded in 72% of the clones (`dyn_class_mpc_only.json`).
- 23:3 is a 20th-order resonance, so this should be checked with more clones and longer runs before the object is called resonant.
- **Class:** detached by the scattering test, and a possible 23:3 resonant object.

### For the MPC

`2022tw58_precovery_ades.psv` holds the six positions above in ADES PSV format. It is a draft: **nothing was submitted to the MPC.** The original finding reports submitting the 2007-12-19 SDSS night and PS1 2012-01-31 in November 2026, but the MPC does not list them yet. Whoever submits should drop the SDSS rows if that submission is accepted.
