---
parent: decam-etno-psdn01
id: archive-precovery-audit
title: "No archive image before 2019 is deep enough; PS1 stack gives 2.1 sigma; DECam-only orbit a = 730.4 ± 1.9 au"
kind: audit
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "Pre-2019 archives hold no image deep enough at PSDN01's place. Six unused DECam exposures show flux at the predicted spot (4.9 sigma), but the PS1 2009-2014 stack gives only 2.1 sigma there, so the orbit is a = 730.4 ± 1.9 au, not ± 0.8."
evidence:
  - label: Pre-2019 archive coverage
    value: "SSOIS (all instruments, 1990-2018) and the NOIRLab archive: no DECam, CFHT, Subaru or VST image holds the 2009-2018 prediction; only PS1, SkyMapper, ZTF, WISE and one INT run, all shallower than the predicted V = 23.6-24.1"
  - label: Unused DECam exposures (2019-2023)
    value: "Six clean exposures: forced flux 0.57 ± 0.12 of the flux predicted from the skydex H (4.9 sigma above zero); off-epoch nulls at the same spots ~0"
  - label: PS1 2009-2014 stack on the DECam-only orbit
    value: "61 warps, noise measured on decoy paths: S/N +2.13 at the orbit (5.86 expected for the skydex H; flux 0.36 ± 0.17 of that); best peak within 3 arcsec 3.46, false-alarm probability 0.40"
  - label: Orbit (W84 only, 13 points, 9-body refit)
    value: "a_bary = 730.3 ± 1.9 au, e = 0.95236 ± 0.00012, q = 34.7931 ± 0.0012 au, i = 29.04603 ± 0.00003 deg"
  - label: Dynamics (41 clones, 20 Myr)
    value: "All clones change a by more than 1.5 % within 10 Myr (median 13 %): a scattering, not detached, orbit; q stays at 34.79-35.15 au"
reproduce:
  command: "python findings/followups/decam-etno-psdn01/code/archive-precovery-audit/fit_orbit.py fit.json findings/code/decam-etno-psdn01/PSDN01_ades.psv"
  files:
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/orbitlib.py
      label: "N-body model (REBOUND IAS15, Sun + 8 planets from DE440s, topocentric observer, light time)"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/fit_orbit.py
      label: "Least-squares orbit fit with covariance and element uncertainties"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/measure_decam.py
      label: "DECam forced photometry, decoys, local Gaia DR3 astrometry, PS1 zero points"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/ps1_null.py
      label: "PS1 warp difference stack along the DECam-only orbit, with decoy-path noise"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/flux_test.py
      label: "Brightness test of used and unused DECam exposures"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/decam_meas.json
      label: "Per-exposure measurements (34 DECam exposures)"
    - path: findings/followups/decam-etno-psdn01/code/archive-precovery-audit/PSDN01_new_W84_draft.psv
      label: "Draft ADES file for the one new DECam position (not submitted)"
  data_inputs: "CADC SSOIS; NOIRLab Astro Data Archive (DECam InstCal, SIA, advanced search); NOIRLab Source Catalog DR2 (Data Lab); Pan-STARRS1 DR2 warps and stacks (ps1images.stsci.edu); PS1 DR2 mean catalog (MAST); Gaia DR3 (ESA TAP); JPL DE440s"
---

## Findings

We looked for images of PSDN01 taken before 2019 and for DECam exposures that the discovery did not use. We also tested the Pan-STARRS1 (PS1) precovery with a separate method. All predictions come from our own N-body fit to the 12 DECam (W84) positions in `PSDN01_ades.psv`. That fit reproduces the skydex DECam-only orbit and every residual to 0.001 arcsec (a = 730.43 au, rms 0.0966 arcsec). [Original Skydex finding](https://skydex.org/decam-etno-psdn01)

![Four panels: DECam forced photometry, PS1 stack map, a over 20 Myr, and the semimajor axis with errors](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/decam-etno-psdn01/assets/archive-precovery-audit/fig_psdn01_precovery.png)

- **The prediction is tight.** The DECam-only orbit places PSDN01 to 1.2 × 0.13 arcsec (1 sigma) in January 2010 and to 0.55 arcsec in 2014. A search before 2019 therefore needs depth, not area. The predicted V is 24.0 in 2010, 23.8 in 2013 and 23.6 in 2016 (H_V = 7.32, r_h = 45.7 to 42.1 au).
- **No archive image before 2019 is deep enough.**
  - We ran SSOIS on the orbital elements for every year from 1990 to 2026. Before 2019 it lists only Pan-STARRS1 (107 warps, 2009-2014, 30-80 s), SkyMapper (87, 2014-2018), ZTF (35, 2018), WISE and eight 40-s INT/WFC B frames (2005). It lists no CFHT, Subaru, VST or Gemini image.
  - We searched the NOIRLab archive for DECam InstCal exposures from 2012-09 onward whose field holds the prediction at their own time. None exists before 2019-01-24. The NOIRLab Source Catalog does cover the 2015-2018 parts of the path. Its measurements there come from nights in 2012-2014 and 2019, when PSDN01 was at least 1.5 deg away.
- **Unused DECam exposures show flux at the predicted spot.** Thirty-four public DECam exposures from 2019 to 2026 hold the prediction. Ten of them put it in a CCD gap, off the chip or on the edge strip. We measured the other 24 at the predicted position, and nothing in the method can move the measurement to a nearby peak.
  - The 12 skydex detections give forced S/N 3.8-9.8. Our centroids agree with the skydex positions to a median of 0.07 arcsec (maximum 0.14 arcsec).
  - Six new exposures have no star or galaxy within 6 arcsec: 2019-01-25 z (×2), 2019-02-13 g, 2020-02-06 i, 2021-02-28 i and 2023-03-08 z. Their combined flux is **0.57 ± 0.12** times the flux predicted from the skydex H values. That is 4.9 sigma above zero.
  - At the same sky spots, other exposures taken when PSDN01 was elsewhere give 0.07 ± 0.09, 0.09 ± 0.09, -0.06 ± 0.23 and -0.02 ± 0.11. So a static source does not explain the flux. This is independent evidence that PSDN01 is real and moves as the DECam orbit predicts.
  - The new exposures find PSDN01 about 0.6 mag fainter than the skydex H values predict. The skydex values may be biased bright because they come only from detected exposures. A lightcurve could also contribute.
- **One new position.** On 2021-02-28 (i, 143 s, EXPNUM 969792), PSDN01 is detected at S/N 3.3. Its offset from the prediction is (-0.29, -0.02) arcsec, with a 0.20-arcsec error. Only 1.3 % of decoy positions in that image reach S/N 3.3. We give this position in the draft ADES file. It does not lengthen the arc.
- **The PS1 2009-2014 stack does not confirm the precovery.**
  - We used 61 PS1 warps (g, r, i, z, y), each with the PS1 stack of the same sky cell subtracted and the stack's sources masked. We stacked them along the DECam-only orbit, which never saw PS1 data. Each warp is weighted by the flux predicted from the skydex H in its band (y taken equal to z).
  - We measured the noise on decoy paths (the same path moved by 6-30 arcsec). It is 1.48 times the pixel-noise estimate, because neighbouring warp pixels are correlated.
  - With that noise, the S/N at the orbit position is **+2.13**. An object as bright as the skydex H predicts would give 5.86. The stack measures 0.36 ± 0.17 of that flux, which agrees with the 0.57 ± 0.12 from the new DECam exposures.
  - The highest point within 3 arcsec of the orbit reaches 3.46 at (+0.50, 0.00) arcsec. However, 40 % of decoy 3-arcsec circles reach a peak at least that high.
  - For 2009-2012 alone, the S/N at the orbit is +1.16, with 3.38 expected. No season, band or half of the data gives a significant value at the orbit position (the highest is +2.50 in i, with 3.46 expected).
  - The PS1 warps therefore cannot carry the +4.87-sigma detection reported on the skydex page. Their constraint on the orbit is weak, so they do not support tightening a to ± 0.82 au. Our stack does not repeat the page's Mode A, which used raw warps with static sources masked. Any such method would still need its noise measured on decoy paths.
- **Orbit.** Without the PS1 points, the DECam data give these values (9-body fit, barycentric J2000 ecliptic, epoch JD 2460000.5 TDB, 1 sigma scaled by sqrt(chi2/dof)):

| Data | N | chi2/dof | a (au) | e | q (au) | Q (au) | i (deg) |
|---|---|---|---|---|---|---|---|
| skydex joint W84 + F51 (page) | 12 + 40 warps | - | 731.01 ± 0.82 | 0.95240 ± 0.00005 | 34.7929 ± 0.0003 | 1427.2 ± 1.6 | 29.04605 ± 0.00003 |
| W84 only (this fit) | 12 | 31.0/18 | 730.43 ± 1.91 | 0.95237 ± 0.00012 | 34.7934 ± 0.0013 | 1426.1 ± 3.8 | 29.04603 ± 0.00003 |
| W84 + 2021-02-28 (this fit) | 13 | 33.0/20 | 730.26 ± 1.86 | 0.95236 ± 0.00012 | 34.7931 ± 0.0012 | 1425.7 ± 3.7 | 29.04603 ± 0.00003 |

- **Dynamics.** We integrated the nominal orbit and 40 clones for 20 Myr, with the Sun and the four giant planets. Every clone changes a by more than 1.5 % within 10 Myr (median maximum 13 %). Under Gladman et al. (2008), that makes PSDN01 a scattering object, not a detached one. The scattering is a slow diffusion of a driven by Neptune at each perihelion. q stays between 34.79 and 35.15 au, and no clone comes within 33 au of the Sun or becomes unbound. This agrees with the 10-Myr result on the page. The Galactic tide and passing stars were not included.

## Checks and limits

- The DECam-only orbit is exactly the skydex orbit, so our predictions test the same hypothesis. Measuring at a fixed predicted position removes the look-elsewhere effect from the DECam test.
- We left out these exposures from the flux test:
  - two with a static source on the target: 2019-01-26 r 30 s (a source on the target pixel, 2.1 arcsec from a Gaia star) and 2019-01-27 r 30 s (a PS1 source 2.5 arcsec away);
  - four with a star 4.6-6 arcsec away (2019-02-14 i, 2020-02-13 i, and 2021-05-02 g ×2).
  - The star's halo can bias the forced flux. For 2020-02-13 i, the same spot measured on 2020-02-12 gives S/N -3.7. The flux of 0.10 ± 0.16 from that exposure is therefore unreliable. After subtracting the off-epoch value, it becomes 0.63 ± 0.21.
- The noise for each DECam exposure is the robust scatter of the forced flux at 400 source-free decoy positions on the same CCD. Zero points come from PS1 DR2 stars on the same CCD. Astrometry uses a local affine fit to 21-129 Gaia DR3 stars, with their proper motions taken to the epoch.
- PSDN01 moves about 70 arcsec a day, so catalog cones spaced in days along the path would leave gaps. We therefore centred each NOIRLab Source Catalog cone on one exposure's own prediction. All orbits here are N-body; no two-body fit is used.
- The PS1 stack was rerun with self-contained scripts (2026-12-10). The warp search now lists each night PS1 observed near the path, which gives 61 warps instead of 55. The predicted flux now uses the skydex H per band rather than solar colours, so the expected S/N rose from 3.07 to 5.86. The S/N at the orbit changed from +1.56 to +2.13, and the conclusion is unchanged. The DECam measurements, the flux tests, the orbit fits and the draft ADES row are the same to rounding.
- The draft ADES file was not sent to the MPC. The 2021-02-28 position is a single 3.3-sigma point, and the MPC should receive it only with the rest of the DECam set.

## Data and reproduction

The scripts are in `code/archive-precovery-audit/`, with every derived table (JSON) and the draft ADES file. The figure numbers are read from those tables by `make_figure.py`. Run the steps in this order: `fit_orbit.py`, `predict_track.py`, `ssois_oe.py`, `find_decam.py`, `fetch_decam.py`, `measure_decam.py`, `flux_test.py`, `offepoch_null.py`, `nsc_targeted.py`, `ps1_null.py`, `dynamics.py`, `write_ades.py`, then `make_figure.py`. Each script's header gives its arguments. The scripts are self-contained: the archive queries, image cutouts and measurements are in `archive.py` and the scripts themselves, and they need only NumPy, SciPy, Astropy, jplephem, Requests and REBOUND. FITS images are not included.
