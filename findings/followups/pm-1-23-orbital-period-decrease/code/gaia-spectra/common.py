"""Clock, folded light curve and readers. Uses the tables of the velocities-and-joint-model follow-up."""
import csv,glob,os,numpy as np,pandas as pd
from astropy.table import Table
H=os.path.dirname(os.path.abspath(__file__)); SIB=os.path.join(H,'..','velocities-and-joint-model'); P0,T0=1.2628,2459000.
def phase(t):  # 0 = deeper dip; Harvard-plate clock
    u=2000+(np.asarray(t,float)-2451544.5)/365.25-2020; return ((t-(1.46+13.01*u-2.4605*u*u)/1440-T0)/P0-.8255)%1
bjd=lambda x:np.ma.asarray(x,float).filled(np.nan)+2455197.5
arr=lambda x:np.ma.asarray(x,float).filled(np.nan)
_r=list(csv.DictReader(open(os.path.join(SIB,'lightcurve_bins.csv')))); LC={b:np.array([[float(r['phase']),float(r['rel_mag'])] for r in _r if r['band']==b]) for b in 'gVr'}
def continuum(b,p):
    d=LC['g' if b=='bp' else 'r']; f=lambda q:10**(-.4*np.interp(q,d[:,0],d[:,1],period=1)); return f(p)/f(np.arange(200)/200).mean()
read=lambda n:Table.read(os.path.join(H,'data',n+'.xml'),format='votable')
def dispersion():
    import gaiaxpy; f=glob.glob(os.path.join(os.path.dirname(gaiaxpy.__file__),'config','dispersion','*DR4*'))[0]; return pd.read_csv(f,comment='#')
