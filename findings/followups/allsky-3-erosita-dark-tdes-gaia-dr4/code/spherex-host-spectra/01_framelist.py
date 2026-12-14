import sys, pyvo
import os
from pathlib import Path
BASE = Path(__file__).resolve().parent                      # committed inputs/outputs live here
WORK = Path(os.environ.get('SPHEREX_WORK', BASE / 'work'))  # downloaded cutouts (~260 MB, not committed)
sys.path.insert(0, str(BASE)); from targets import TARGETS
s = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
for k, t in TARGETS.items():
    q = f"""SELECT o.obs_id, o.obs_collection, o.energy_bandpassname, o.t_min, o.em_min, o.em_max, a.uri
    FROM spherex.obscore o JOIN spherex.plane p ON o.obs_publisher_did = p.obs_publisher_did
    JOIN spherex.artifact a ON a.planeid = p.planeid
    WHERE a.producttype = 'science' AND CONTAINS(POINT('ICRS',{t['ra']},{t['dec']}), o.poly)=1"""
    r = s.search(q, maxrec=100000).to_table()
    r.write(f'{BASE}/frames_{k}.csv', overwrite=True)
    print(k, len(r), sorted(set(r['obs_collection'])), r['uri'][0])
