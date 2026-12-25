---
parent: gaia-083726-001811-candidate-triple
id: white-dwarf-member-and-1999-position
title: The third star is a white dwarf, and SDSS images show it already travelling with its neighbour in 1999
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-25
summary: B is a hydrogen white dwarf near 8,400 K whose brightness puts it at the system's distance. SDSS images from 1999-2000 show the same A-B offset as Gaia, which excludes a fixed background star. Binding of C remains unproven.
images:
  figure: findings/followups/gaia-083726-001811-candidate-triple/assets/white-dwarf-member-and-1999-position/figure.webp
  figure_caption: "Left: position of B relative to A in SDSS (1999-2000) and Gaia (2017.5). Crosses show where a fixed background star would have been. Right: DESI spectrum of the blended pair with a white dwarf plus M dwarf fit."
evidence:
  - label: A-B offset in 1999.2 (SDSS griz)
    value: 0.255 arcsec west, 0.714 south; Gaia 2017.5 gives 0.249 and 0.744. A fixed background star predicts 0.17 and 1.29
  - label: B type
    value: hydrogen (DA) white dwarf; best Teff near 8,500 K from the DESI spectrum and from the SDSS spectrum, 8,250-8,500 K from Legacy Survey g, r, z
  - label: B distance from brightness
    value: 293-308 pc for log g = 8 (0.60 solar masses); the three parallaxes give 294 pc
  - label: Velocity
    value: A+B +32.6 km/s (DESI, set by the M dwarf); C +30.1 +/- 5.2 km/s (Gaia)
  - label: Outer pair speed on the sky
    value: 0.40 km/s (90% range 0.12-0.75) against a maximum escape speed of 0.55 km/s
reproduce:
  command: python findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/sdss_offset.py
  files:
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/fetch_desi.py
      label: Extracts the DESI spectrum
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/fetch_mdwarf_templates.py
      label: Extracts DESI M-dwarf templates
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/fetch_sdss_frames.py
      label: Downloads the SDSS frames
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/fetch_wd_models.py
      label: Downloads white-dwarf spectra and filters
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/sdss_offset.py
      label: Measures the 1999-2000 A-B offset
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/injection_test.py
      label: Injected-pair control test
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/photometry_fit.py
      label: White-dwarf colour and distance fit
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/spectrum_fit.py
      label: White dwarf plus M dwarf spectral fit
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/binding.py
      label: Sky speeds and escape limits
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/star_c.py
      label: Tests of C against similar Gaia stars
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/figure.py
      label: Draws the figure
    - path: findings/followups/gaia-083726-001811-candidate-triple/code/white-dwarf-member-and-1999-position/gaia_comparison.csv
      label: Gaia DR4 comparison stars
  data_inputs: "Gaia DR4, SDSS frames and spectrum 12525-58932-0600, DESI DR1, Legacy Survey DR10, GALEX, Koester and Bergeron white-dwarf models. Run the fetch scripts first, in the same folder; fetch_wd_models.py also needs the SVO koester2 list saved as mod/svo.xml and the Bergeron Table_DA saved as mod/T_DA."
---

## Findings

- **B did not stay behind.** We fitted two stars to SDSS images from 1999.2, 2000.3 and 2000.9, using six nearby stars in turn as the image profile. B sits within about 0.07 arcsec of its Gaia offset from A in all three averages. A background star with no motion would have been about 0.5 arcsec farther south. The fixed-background fit is worse by at least 138 in chi-square for every run and profile. Fake pairs added at both positions were recovered to about 0.02 arcsec.
- **B is a white dwarf.** Legacy Survey DR10 separates the pair. B has g = 20.38, r = 20.30, z = 20.50, far too blue for a normal star this faint at this distance. The blended DESI (70 minutes) and SDSS spectra show broad hydrogen absorption beneath the M dwarf. Adding a hydrogen white dwarf instead of a featureless blue source improves chi-square by about 50 in each spectrum. Both prefer about 8,500 K.
- **Its distance matches without using its parallax.** A standard 0.60 solar-mass white dwarf (log g = 8) with these colours would lie at 293-308 pc. The system is at 294 pc. The white dwarf has been cooling for about 1 billion years. The GALEX NUV source (21.7 +/- 0.4) agrees with the prediction.
- **A is an active M dwarf**, about M4-M5, with H-alpha emission.
- **C is probably part of the system, but binding is not proven.** Velocities agree within a loose 5 km/s error. Using catalogue errors, the sky speed is below the escape limit in 77% of draws. That is not a probability of being bound, because the line-of-sight speed and separation are unknown.
- **C may itself be a close pair.** Its Gaia positions show a threefold pattern with scan angle (0.48 mas) that A and B do not show. About 5% of similar stars are as bright for their colour and about 6% have as strong a scan signal. This is a hint only. C has no entry in the Gaia DR4 acceleration, multiplicity or resolved-pair tables we checked.

## Limits

- White-dwarf gravity is assumed, not measured, from the spectrum: the blend and M-dwarf templates limit it. The mass follows from assuming B is at the system's distance.
- Both spectral fits use the same few DESI M dwarfs as templates, so the two spectral fits share that systematic error.
- The DESI velocity error of 0.4 km/s is statistical only.
- No earlier mention of these source names was found in SciX full text or SIMBAD. That does not establish priority.

## Next step

Velocities good to about 0.2 km/s for A and C could rule out a bound outer pair, or strongly support one. Adaptive-optics imaging of C would test whether it is double.

Analysis and drafting by Claude, directed by James Guillochon.
