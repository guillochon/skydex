"""Independent Gaia DR4 retrieval: source summary, variability tables, alerts, and epoch photometry via DataLink."""
import io, sys, requests, pyvo, numpy as np
from astropy.table import Table
sys.path.insert(0, 'scripts'); from targets import TARGETS
g = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
ids = ','.join(t['gaia_dr4'] for t in TARGETS.values())
def q(sql):
    try: return g.search(sql).to_table()
    except Exception as e: return f'ERR {e}'
print(q(f"SELECT source_id, ra, dec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, phot_variable_flag, has_epoch_photometry, classprob_dsc_combmod_galaxy, ruwe FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"))
for tab in ['vari_summary', 'vari_agn', 'vari_classifier_result', 'vari_flaring_star', 'galaxy_candidates', 'qso_candidates']:
    r = q(f"SELECT * FROM gaiadr4.{tab} WHERE source_id IN ({ids})")
    print('==', tab, r if isinstance(r, str) else (len(r), r.colnames[:15] if len(r) else ''))
    if not isinstance(r, str) and len(r): r.write(f'data/gaia_dr4_{tab}.ecsv', overwrite=True); print(r)
for k, t in TARGETS.items():
    url = 'https://gea.esac.esa.int/data-server/data'
    r = requests.get(url, params=dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY', ID=f"Gaia DR4 {t['gaia_dr4']}", FORMAT='csv', RELEASE='Gaia DR4', DATA_STRUCTURE='INDIVIDUAL'), timeout=300)
    print(k, r.status_code, r.headers.get('content-type'), len(r.content))
    open(f'data/{k}_gaia_dr4_epoch_raw.bin', 'wb').write(r.content)
