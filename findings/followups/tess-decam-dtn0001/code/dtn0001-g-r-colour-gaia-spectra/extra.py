import phot,sys
f=sys.argv[1];phot.F[f+'g']=phot.F[f];phot.main(f+'g')
from astropy.table import Table;import numpy as np
t=Table.read(f'phot_{f}g.fits');k=np.argsort(np.array(t['dtar']));print(f,t['dtar','flux','eflux','ap06','ap08','G','flags'][k[:4]])
