"""Expose a MOSFiT model stack as a function of physical parameters: flux density (uJy) at each (mjd, band)."""
import json,os,numpy as np
from mosfit.fitter import Fitter
EBV='0.0253'
INS=dict(p=('PS1','PS1'),d=('DECam','DECam'),v=('VST','OmegaCAM'),G=('Gaia','Gaia'))
class Grab(Fitter):
    def fit_data(self,*a,**k): self.saved=self._model; return None,None,None
def load(name,pts,par,tag='x'):
    phot=[dict(time=f'{t:.4f}',u_time='MJD',band=b[1],telescope=INS[b[0]][0],instrument=INS[b[0]][1],system='AB',magnitude='20.0',e_magnitude='0.1',source='1') for t,b in pts]
    n=f'E{tag}'; json.dump({n:dict(name=n,alias=[dict(value=n,source='1')],sources=[dict(name='x',alias='1')],ebv=[dict(value=EBV,source='1')],photometry=phot)},open(n+'.json','w'))
    json.dump(par,open(f'par_{tag}.json','w'))
    f=Grab(quiet=True,exit_on_prompt=True); f.fit_events(events=[n+'.json'],models=[name],parameter_paths=[f'par_{tag}.json'],iterations=0,write=False)
    return f.saved
