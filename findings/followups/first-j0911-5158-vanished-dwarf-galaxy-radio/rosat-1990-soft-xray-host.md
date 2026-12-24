---
parent: first-j0911-5158-vanished-dwarf-galaxy-radio
id: rosat-1990-soft-xray-host
title: A very soft X-ray source in 1990 and a quiet host point to a tidal disruption
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: ROSAT saw a very soft X-ray source at this galaxy in 1990 that had faded by 1992. The radio then rose from 3.9 mJy (1993) to 11 mJy (1997). The host forms almost no stars, so a tidal disruption fits best.
coords:
  ra_deg: 137.791478
  dec_deg: 51.973238
reproduce:
  command: python3 findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/audit.py
  files:
    - path: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/audit.py
      label: Recomputes the radio, X-ray, chance and energy numbers (needs numpy)
    - path: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/history.csv
      label: Dated X-ray, optical and radio history
    - path: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/rosat_photons.csv
      label: ROSAT photons within 14 arcmin of the host, 1990 and 1992
    - path: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/nvss_controls.csv
      label: NVSS and FIRST fluxes of the target and 42 control sources
    - path: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/code/rosat-1990-soft-xray-host/host_spectrum.csv
      label: Host spectrum and stellar model fit
  data_inputs: "ROSAT RS930817N00 and RP201127N00 events, 1RXS and 2RXS catalogs, NVSS, FIRST, WENSS, TGSS, LoTSS DR2 and DR3, VLASS, SDSS/BOSS DR17, DSS plates, Gaia DR3, BATSE catalog"
plot:
  mode: timeseries
  x_label: Year
  y_label: 1.4 GHz flux density (mJy)
  series:
    - label: Detections (NVSS, FIRST)
      color: "#1d4ed8"
      style: points
      points:
        - [1993.87, 3.9]
        - [1997.33, 11.12]
    - label: VLASS 3-sigma limits scaled to 1.4 GHz
      color: "#64748b"
      style: points
      points:
        - [2019.29, 0.83]
        - [2021.89, 0.85]
        - [2024.5, 0.85]
images:
  figure: findings/followups/first-j0911-5158-vanished-dwarf-galaxy-radio/assets/rosat-1990-soft-xray-host/figure.webp
  figure_caption: "Top: ROSAT soft photons around the host in 1990 and 1992 (circle radius 1.5 arcmin), and the radio history. Bottom: NVSS/FIRST flux ratio against 42 neighbors, and the host spectrum (gray) with a stellar fit (blue)."
evidence:
  - label: X-rays, October 1990
    value: "0.064 +/- 0.018 ct/s, no photons above background over 0.5 keV; 41.8 arcsec from the host"
  - label: X-rays, October 1992
    value: "Rate about 0.15 times that of 1990; a steady source is disfavored at 2.1 to 3.4 sigma"
  - label: Chance X-ray match
    value: "5e-4 for any ROSAT source this strong, 3e-5 for one this soft (before counting the catalogs searched)"
  - label: Radio rise
    value: "3.90 +/- 0.55 mJy (NVSS, 1993-11-15) to 11.0 mJy (FIRST, 1997-05-02)"
  - label: Radio now
    value: "0.04 +/- 0.10 mJy at 3 GHz (VLASS mean); faded more than 23 times"
  - label: Host
    value: "Star formation below about 0.002 solar masses per year in the fiber; 1.6 to 2.6 billion solar masses"
---

## Findings

**In short.** A very soft X-ray source appeared at this galaxy in 1990. The radio source brightened over the next few years and then vanished. The galaxy makes almost no new stars. A star torn apart by a central black hole explains all three.

**X-rays.** The ROSAT survey source 2RXS J091105.7+515807 (also in 1RXS) was seen on 15 to 17 October 1990. It lies 41.8" from the galaxy. That is a large offset, but about 4 to 5% of true matches of similar strength are this far off, judging from ROSAT matches to known active galaxies. In the raw photons, 13 soft counts fall within 1.5' of the galaxy where 1.9 are expected, and no hard ones. A pointing in October 1992 caught the galaxy 52' off axis. The source was then much fainter or gone. The significance of the fading depends on the aperture and on how much light the off-axis blur loses.

**Other X-ray counterparts.** Two ordinary stars (g = 15.1 and 15.6) lie 40" and 31" from the X-ray position, but normal stellar coronae are not this soft. No SDSS object brighter than g = 22 within 60" is blue enough to be a quasar or white dwarf (u - g < 0.6). A flare in one of the faint background galaxies cannot be excluded.

**Radio.** The NVSS image header gives 15 November 1993, so NVSS came before FIRST. Header dates mark the observing run, so the exact day may differ by weeks. The source therefore rose by 2.8 times. Beam size cannot cause this, because the larger NVSS beam should collect more flux, not less. None of 42 compact neighbors has an NVSS/FIRST ratio below 0.74; the target has 0.36. LoTSS still detects 1.51 +/- 0.10 mJy at 144 MHz, 0.14" from the FIRST position.

**Position.** FIRST is 0.17" from the galaxy center. Similar FIRST sources scatter by 0.17" (median) and 0.43" (90%) from SDSS point sources, so the source is central to within about 0.5 kpc.

**Host.** The parent calls it a compact blue dwarf, but the SDSS spectrum shows a quiet galaxy with strong Balmer absorption (H-delta 5.1 +/- 0.8 Å) and stars of about 0.6 to 2.5 billion years plus an older population. H-alpha is only a 3-sigma hint. No [O III], He II or broad line is secure. The infrared color (W1 - W2 = 0.18) shows no active nucleus. Scaling relations suggest a black hole of a few times 10^5 to 10^6 solar masses, uncertain by several times.

**What it was.** If the radio spectrum peaked near 1.4 GHz in 1997, the outflow carried at least 6 x 10^50 erg and had averaged about 0.1c since 1990. Those are normal values for radio-bright disruptions, and radio delays of years are common in them. The low star formation argues against a core-collapse supernova, a long gamma-ray burst or a young magnetar. This also differs from FIRST J1419+3940, whose host forms stars.

**My judgment of the odds.** Tidal disruption about 75%, flare of a weak active nucleus about 15%, anything else about 10%.

## Limits

- The X-ray match was found after searching many catalogs, so the chance rates are optimistic. Even 20 independent tries would leave about 0.1% for a source this soft.
- 1990 gives a latest start date only if the X-rays belong to this galaxy.
- Plates from February 1991, December 1996 and February 1997 show no optical flare. The 1991 plate rules out added light brighter than about r = 19.5, which is a weak limit.
- BATSE lists 30 bursts before May 1997 whose 2-sigma error circles include the galaxy, against 21 expected (1% of random positions do as well). Tighter cuts give no excess (4 to 40%), so I claim no match. BATSE started in 1991, after the X-ray source.
- The faint 144 MHz source could be the aging remnant or a weak permanent nucleus.

## Next test

Deep VLA imaging at 1 to 10 GHz would show whether a remnant remains. VLBI could then measure its size: after 36 years at 0.1c it would span about 2 milliarcseconds. A deep X-ray image would test for a permanent nucleus.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
