"""Download the Gaia DR4 epoch spectra of PM 1-23 into data/."""
import os,sys,time,requests
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from astropy.table import Table
S=3049278041153797760; H=os.path.dirname(os.path.abspath(__file__)); os.makedirs(os.path.join(H,'data'),exist_ok=True)
def get(kind):
    for k in range(5):
        try:
            r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(ID=f'Gaia DR4 {S}',RETRIEVAL_TYPE=kind,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='votable'),timeout=60); r.raise_for_status()
            t=Table.read(BytesIO(r.content),format='votable'); assert len(t) and (t['source_id']==S).all(); open(os.path.join(H,'data',kind+'.xml'),'wb').write(r.content); return kind,len(t)
        except Exception as e: err=e; time.sleep(4)
    raise SystemExit(f'{kind}: {err}')
with ThreadPoolExecutor(2) as p: print(list(p.map(get,['EPOCH_SPECTRUM_RVS','EPOCH_SPECTRUM_XP'])))
