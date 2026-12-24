"""Download the public inputs into raw/ and mod/ (Gaia DR4 epoch astrometry and mean XP spectra; Montreal white-dwarf tables)."""
import requests,os,tarfile
os.makedirs('raw',exist_ok=True);os.makedirs('mod',exist_ok=True)
for n,s in(('A','2909342818326298112'),('B','332248057157474176')):
    for t in('EPOCH_ASTROMETRY','MEAN_SPECTRUM_XP'):
        r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE=t,ID='Gaia DR4 '+s,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='csv'),timeout=300);r.raise_for_status();open(f'raw/{n}_{t}.csv','w').write(r.text)
r=requests.get('https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/AllTables.tar.gz',timeout=300);open('mod/t.tar.gz','wb').write(r.content)
with tarfile.open('mod/t.tar.gz') as t:t.extractall('mod',filter='data')
