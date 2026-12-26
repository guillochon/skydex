# PM 1-23 from 1926 to 2026

Environment: Python 3.12 with `numpy scipy pandas astropy requests matplotlib asassnV3==0.3.8`.
Make an empty working folder and run every script from there. Each takes under two minutes.

1. `fetch.py` downloads ASAS-3, Pan-STARRS1, SkyMapper, ASAS-SN and Harvard (DASCH DR7) data into `raw/`. ASAS-SN needs a free token in `ASASSNV3_TOKEN`.
2. `harvard_scan.py subsets`, `scramble`, `neighbours`, `period`: plate period search and its controls.
3. `templates.py`, then `phase_tables.py`, then `joint.py fit`: light-curve shapes, chi-square against time shift for each block, joint parabola.
4. `joint.py q` lists other curvatures (other cycle counts). `joint.py c` adds a cubic term.
5. `figure.py` writes `timings.csv` and the figure. `mechanisms.py` prints the rates and the forecast.

Conventions: clock = 1.2628 d from BJD 2459000.0 (TDB). Time shift in minutes = a + b u + q u^2, u = years since 2020.0. Best fit a = 1.42, b = 13.06, q = -2.4585.
`other_half_preferred_by` in `timings.csv` is the chi-square by which the opposite half of the orbit (909 min away) fits that block better; the timing listed is the one nearest the parabola.

Choices made after looking at the data: plate cuts (1920-1956, catalogue error under 0.5 mag, within 1.1 mag of the median, series with 8 or more points), a 0.12 mag error floor, 8 min of extra scatter on ASAS-SN seasons, and the time blocks. The first plate search used slightly different cuts (magnitude 13.6 to 15.8), kept the same number of plates (218) and gave the same peak.
`harvard_points.csv` holds the 218 plate magnitudes used.

Plate times: `lib.py` adds 390.7 min to mf10116 and mf10124 (April 1926). DASCH DR7 used the longitude of Bloemfontein for them, but the logbook places the telescope at Arequipa. The shift is applied only while the archive serves the old times.
