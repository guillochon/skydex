---
parent: ogle-2016-blg-0357
id: refit-controls-galactic-odds
title: "The lens is most likely an ordinary star near 0.9 solar masses, and imaging it is harder than thought"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "An independent refit confirms the deflection and the parallax. Correlated noise lowers the mass to 1.35 and Galactic priors to 0.92 (+0.24/-0.19) solar masses. Odds: star or close pair 77%, white dwarf 20%, neutron star 1-9%."
reproduce:
  command: python findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/profile.py two
  files:
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/model.py
      label: Joint OGLE, Gaia photometry and along-scan model with correlated noise
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/profile.py
      label: Mass and parallax profiles
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/ctl.py
      label: Same deflection fit on 83 unlensed neighbours, with time shifts and injections
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/inject.py
      label: Injected events at the real epochs
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/gal.py
      label: Galactic model, mass functions, extinction and lens light
    - path: findings/followups/ogle-2016-blg-0357/code/refit-controls-galactic-odds/results.json
      label: Derived numbers quoted here
  data_inputs: "Gaia DR4 epoch astrometry and photometry (event and 83 neighbours), OGLE-IV EWS photometry and field colours, 2MASS, archive listings"
images:
  figure: findings/followups/ogle-2016-blg-0357/assets/refit-controls-galactic-odds/figure.webp
  figure_caption: "Left: cost of each lens mass with and without correlated noise, and the 68% range with Galactic priors. Middle: the event's deflection pattern fitted to real unlensed neighbours. Right: expected brightness of a single-star lens against the source giant."
evidence:
  - label: Refit
    value: "thetaE = 1.18 +/- 0.23 mas, piE = 0.107 +/- 0.013, M = 1.35 (+0.34/-0.30) solar masses (flat priors, u0 < 0)"
  - label: Parallax test
    value: "delta chi2 = 39-71 for eight noise models; photometry alone allows piE = 0.10-0.44 (95%)"
  - label: Real-star controls
    value: "0 of 70 clean neighbours reach 1.17 mas (scatter 0.35 mas); errors about 1.2 times too small in shifted trials"
  - label: With Galactic priors
    value: "M = 0.92 (+0.24/-0.19) solar masses at 5.1 (+0.7/-0.6) kpc"
  - label: Lens type
    value: "single star 58%, close pair 20%, white dwarf 20%, neutron star 2.4% (1-9%)"
  - label: Imaging
    value: "63 +/- 12 mas at position angle 91 +/- 11 deg in mid-2027; a star would be 6.8 mag fainter than the source in K, 2.9 in B"
---

## What this adds

I refitted the raw Gaia DR4 epochs (48 along-scan transits, 50 G points) and the 559 OGLE points with separate code. I then tested the parallax against slow baseline changes, ran the same fit on real unlensed neighbours, and weighed the lens types with a Galactic model.

The finding's numbers reproduce. With its kind of noise model I get thetaE = 1.22 +/- 0.21 mas, piE = 0.092 and a best-fit mass of 1.63 solar masses. The u0 < 0 solution is better by delta chi2 = 11.

## The parallax is real, but its size depends on the noise model

- The OGLE baseline is not white. Season averages move by about 5 mmag, as expected for a cool giant. The likelihood prefers two correlated terms: 4.3 mmag over 1.1 days and 2.5 mmag over 74 days (ln L higher by 94 than white noise).
- I tried eight noise models: white, correlated, a slope, free season offsets, three levels of slow noise, and only the data within 200 days of the peak. The photometry prefers a parallax in all of them, by delta chi2 = 39-71.
- The east component goes up, from 0.091 with white noise to 0.096-0.116. So the mass goes down. With the best noise model it is 1.35 (+0.34/-0.30) solar masses for u0 < 0 and 1.12 (+0.37/-0.34) for u0 > 0.
- The photometry fixes only the east component. By itself it allows piE = 0.10-0.44 (95%, u0 < 0). The small total parallax, and so the mass, depends on the direction of the Gaia deflection.

## The deflection stands up to real-star controls

- I fitted the event's own deflection pattern to Gaia epochs of 83 neighbours with G = 15.6-16.6. Of the 70 with RUWE < 1.2, none reaches 1.17 mas and none is above 2.3 sigma. The scatter is 0.35 mas.
- I moved the pattern to random times and directions (998 fits on 69 of these stars). The errors look too small by a factor of 1.23 +/- 0.06, and the tails are heavy. Five fits from two stars pass 4 sigma, and one passes the event's level (5.2 sigma).
- So the deflection is real at about 4.3 sigma, not 5. Adding a 1.2 mas signal to the clean neighbours gives back 1.15 (+0.41/-0.32) mas, with no clear bias.
- In 1460 simulated events the mass is not biased: a true 1.35 gives 1.36 (+0.35/-0.33). The right sign of u0 is chosen 98% of the time at that mass. None of 293 events without a deflection gives thetaE above 1.17 mas.

## What the lens probably is

- The lens moves at -5.3 +/- 1.4 mas/yr in Galactic latitude. At 4 kpc that is about 100 km/s out of the plane, too fast for most disc stars. A smaller deflection and a more distant lens are more natural, and the data allow both.
- With density, motion and event-rate weights the mass is 0.92 (+0.24/-0.19) solar masses and the distance 5.1 (+0.7/-0.6) kpc. With errors widened by 1.3 it is 0.85 (+0.26/-0.20).
- Odds: single star 58%, close pair of stars 20%, white dwarf 20%, neutron star 2.4%. Across changes in extinction, bar density, kicks, neutron star numbers and error size, the ranges are 52-59%, 16-23%, 19-24% and 1-9%.
- Main priors: white dwarfs 7% (thin disc) to 17% (bar) of the number of stars, neutron stars 0.7-1.0% with 200 km/s kicks per axis, and 15% of stars in close pairs that act as one lens.
- The blend is now 3.8 +/- 2.8% of G, about G = 19.6, and is consistent with zero. A 0.9 solar mass star behind the dust would give only 0.8% of I. So the measured blend neither shows nor rules out the lens.
- I measured the dust from the OGLE red clump (I = 16.8, V-I = 2.77), giving A_I of about 2.15.

## Imaging: where to look and in which band

- The finding expects a K = 15.5-16.5 lens that is easy to resolve. The source is a K = 10.65 giant, and a typical single-star lens would have K = 17.4. That is 6.8 mag fainter, at about the diffraction limit of an 8-10 m telescope.
- The contrast is lower in the blue, because the source is very red: about 5.2 mag in I, 3.9 in V and 2.9 in B. HST in a blue or near-ultraviolet filter looks better than adaptive optics in K. The B value uses standard giant colours, not a measurement.
- Predicted separation with Galactic priors: 63 +/- 12 mas in mid-2027, 69 +/- 13 (2028.5), 80 +/- 15 (2030.5) and 91 +/- 17 (2032.5), at position angle about 91 +/- 11 deg. Flat priors give 85 +/- 17 mas at 99 +/- 9 deg in 2027.
- A neutron star would be further out, 88 +/- 10 mas in 2027. A separation above 85 mas without a star would favour a remnant.

## Archives

- I found no HST or Keck NIRC2 imaging here. VVV, VVVX and VPHAS+ cover the field, but at about 0.7 arcsec they cannot split the pair. The VIRAC2 catalogue has no entry for the source, which is probably saturated.
- KMTNet lists no 2016 event here. NEOWISE has no usable point during the event. So no other public light curve tightens the parallax.

## Limits

- The controls test the Gaia deflection, not the OGLE parallax. A binary source that mimics parallax was not tested.
- The Galactic model and the star brightness table are approximate. The odds shift by more than their sampling error if the inner disc is colder or hotter than assumed.
- The noise models were chosen after seeing the baseline. The 1.3 error factor came from the control stars.
- The same Gaia epochs are used as in the finding, so this is not independent evidence for the deflection. Gaia DR5 would be.
- Claude (Anthropic) did the analysis and drafting under the author's direction.

To rerun, work inside the code folder: `profile.py white`, `profile.py two`, `ctl.py`, `inject.py 0 85`, then `mc.py` for each sign and `final.py` (numpy, scipy, numba, pandas, astropy, emcee, psutil; Windows only for `quiet.py`).
