#!/bin/sh
# Run from the root of the skydex repository. Downloads about 100 MB of cutouts into the current folder.
# pip install numpy scipy pandas astropy matplotlib requests sncosmo s3fs asdf roman_datamodels gwcs psutil lz4 fsspec aiohttp
set -e
C=findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves
mkdir -p stamps rom
python $C/01_antares_alerts.py          # alert list and photometry
python $C/02_rubin_stamps.py            # difference stamps; rerun until no new files appear (rate limited)
python $C/03_rubin_split.py             # A and B fluxes per night
python $C/04_split_controls.py
python $C/05_hst_cutout.py jfq8on010_drc 700
python $C/06_hst_photometry.py
python $C/07_roman_cutouts.py
python $C/08_host_under_a.py
for z in .5 .65 .72 .771 .85 .9 1.0 1.15; do python $C/09_salt3_fits.py keep $z; python $C/09_salt3_fits.py drop $z; done
python $C/10_other_types.py hsiao nugent-sn91t nugent-sn2p nugent-sn2l nugent-sn2n nugent-sn1bc v19-1998bw-corr v19-2007gr-corr v19-iptf13bvn-corr v19-2011dh-corr snana-2004fe nugent-hyper
python $C/11_lens_numbers.py
python $C/12_figure.py
