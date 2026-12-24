"""data/phot.csv: ZTF fluxes from ztf_diff.py, nightly ATLAS fluxes from radio-brightening-2026, DECam from decam_diff.py."""
import csv,sys
W=csv.DictReader(open('../radio-brightening-2026/optical_nightly.csv'))
R=[(float(r['mjd']),r['band'],float(r['flux']),float(r['err'])) for r in csv.DictReader(open('data/ztf_diff.csv')) if r['status']=='ok']
R+=[(float(r['mjd']),'a'+r['band'],float(r['flux_uJy']),float(r['err_uJy'])) for r in W if r['survey']=='ATLAS']
R+=[(59270.12197,'di',1.1945019116757511,2.071263717681333),(59309.07706,'du',17.182365934277474,11.98387132204831)]   # decam_diff.py, with the scatter of neighbouring residuals added in quadrature
w=csv.writer(open('data/phot.csv','w',newline='')); w.writerow(['mjd','band','flux','err']); w.writerows(sorted(R)); print(len(R))
