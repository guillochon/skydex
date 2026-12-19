"""Gaia DR3 and 2MASS PSC within 8' of the target (VizieR); used for astrometry and Ks/J/H zero points."""
from astroquery.vizier import Vizier
import astropy.units as u
from astropy.coordinates import SkyCoord
c = SkyCoord(169.553735, -32.828286, unit='deg')
v = Vizier(row_limit=-1, columns=['**'])
v.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
g = v.query_region(c, radius=8*u.arcmin, catalog='I/355/gaiadr3')[0]
g[['RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag','BP-RP','RUWE']].write('gaia_dr3_8arcmin.csv', overwrite=True)
t = v.query_region(c, radius=8*u.arcmin, catalog='II/246/out')[0]
t[['RAJ2000','DEJ2000','Jmag','e_Jmag','Hmag','e_Hmag','Kmag','e_Kmag','Qflg','Cflg','Xflg']].write('2mass_8arcmin.csv', overwrite=True)
print(len(g), len(t))
