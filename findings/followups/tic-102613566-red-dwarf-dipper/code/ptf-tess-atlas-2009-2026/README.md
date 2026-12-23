# Files for ptf-tess-atlas-2009-2026

`uv run --with numpy --with pandas --with matplotlib --with pillow python make_figure.py` rebuilds the figure from the tables here. The other scripts need raw data that are not attached (survey images, TESS cutouts, ATLAS light curves).

## Tables

- `star_nights.csv`: nightly values of the star in PTF, ZTF, ATLAS and Gaia. `loss` is the missing fraction of the normal brightness; `dip` marks nights that pass the rule below, `bright` nights that pass it upwards, `secure` dips that belong to a secure event. `events.csv`: the same, grouped into events.
- `joint.json`: nights and dips per survey for the star and the comparison stars; clustering and period tests. `injections.csv`: how often boxes of given depth and length are observed and recovered. `colours.csv`: ZTF g and r on the same nights.
- `tess_6h.csv`: TESS change in 6-hour medians, as a fraction of the star's normal light, at the star and at three positions rotated about the G = 10.8 neighbour. `tess_tests.json`: hold-out nulls, injections, flux scale.
- `ptf_bright_nights.json`: PTF frames of 2 February, 17 July and 24 September 2012, with comparison stars.
- `ptf_2012_09_24.csv`: the three images of that night, for the star and comparison stars.
- `atlas_results.json`: ATLAS nights, scatter and dips for the star and control positions. `targets.csv`: those positions.
- `plates.json`, `youth.json`, `summary_parts.json`: sky-survey plates; Hα and co-moving-star tests; TESS, PTF and edge-speed numbers.

## Method

- **PTF and ZTF images** (`ap_phot.py`, `im_cal.py`): 3-arcsec apertures at Gaia DR3 positions moved to the epoch, sky from a 7-12 arcsec ring, zero point from bright isolated field stars, normal level = the star's own median per band and detector. A PSF fit (`forced.py`) was used as a cross-check. It confirms every PTF dip, but fails on ZTF frames sharper than about 1.2 arcsec, so apertures are used throughout.
- **ZTF light curves** (SNAD copy) supply the ordinary nights. Dip nights are re-measured on the images where the frame passes the quality cuts, and images extend the series from October 2025 to February 2026. The catalogue point of 11 December 2019 (0.87 mag) is left out: its own hazy image gives a deeper dip (1.2 mag with the PSF fit).
- **Dip rule** (`joint.py`): in red bands (PTF R, ZTF r, ATLAS o, Gaia G) at least 12% faint at 5 sigma or more; in g and ATLAS c at least 20% faint at 4 sigma or more. Dips up to 10 days apart count as one event. The rule was set after the first look at the light curves, so the comparison stars, not the sigma values, show how often it misfires.
- **Mirror test and secure events** (`joint.py`, `mirror.py`, `flares.py`): the same rule turned upwards finds nights when the star is too bright. An event is secure if a night is deeper than the largest brightening (21.8% in red, 42.5% in ZTF or PTF g), if a second band or survey is low at 4 sigma or more within half a day, if two consecutive nights in one band pass, or if one PTF R frame is deeper than the red limit at 5 sigma. Of 595 PTF R frames, one is that faint (24 September 2012) and one that bright (2 February 2012, fading in the next frame). ATLAS c brightenings (up to 60%) are not used for the g limit. These criteria were chosen after seeing the data.
- **ATLAS** (`atlas_submit.py`, `atlas_analyze.py`): difference-image fluxes; exposures with `duJy >= 70`, `chi/N >= 6`, a 5-sigma limit brighter than 17.8 or a PSF wider than 5.2 px are dropped. The zero level is set per filter and per reference period, leaving out 2-18 December 2019. Flux on the undifferenced images gives the same dips.
- **TESS** (`tess_all.py`, `tess_test.py`): 21 x 21 px full-frame cutouts, sectors 19, 26, 59, 73, 86. Each frame has the out-of-dip median subtracted. Six common modes, learned from pixels more than 4.5 px from the star, are removed with coefficients fitted outside the dips (2-19 December 2019; 7-16 December 2022). The residual is fitted with a point source at the star, one at the neighbour and a plane. The star's normal TESS flux (61.6 e/s) comes from scaling the sector 19 curve to ATLAS, ZTF and Gaia RP. Results with 3 and 10 modes are similar.
- **Period and clustering** (`joint.py`): Rayleigh power of the event dates at 5-2,000 days, and the median gap between events, against dates drawn at random from nights on which the star was measured. Done for the 11 secure events and for all 15.
- **Edge speed** (`tables.py`): a straight opaque edge crossing a uniform disc, hiding 27% in 87 minutes.
- **Plates** (`plates.py`): apertures on the Digitized Sky Survey, calibrated on field stars in G and BP-RP. The star is redder than almost all of them.
