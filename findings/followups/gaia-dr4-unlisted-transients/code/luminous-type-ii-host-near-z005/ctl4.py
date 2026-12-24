import csv,numpy as np,requests,time,io
from concurrent.futures import ThreadPoolExecutor as X
from astropy.coordinates import SkyCoord
B=[r for r in csv.DictReader(open('bts.csv')) if r.get('redshift') not in('','-',None)]
A=[r for r in csv.DictReader(open('alerts.csv',encoding='utf8')) if r['#Name'][4:6] in('18','19') and float(r[' AlertMag'] or 99)<18.3]
b=SkyCoord([r['RA'] for r in B],[r['Dec'] for r in B],unit=('hourangle','deg'));a=SkyCoord([float(r[' RaDeg']) for r in A],[float(r[' DecDeg']) for r in A],unit='deg')
i,d,_=a.match_to_catalog_sky(b);M=[(A[k]['#Name'],B[i[k]]['type'],float(B[i[k]]['redshift']),float(A[k][' AlertMag'])) for k in range(len(A)) if d[k].arcsec<2]
M=[m for m in M if m[1].startswith(('SN II','SLSN','SN Ia')) and 'IIb' not in m[1]];print(len(B),len(A),len(M))
import collections;print(collections.Counter(m[1] for m in M))
P=sorted([m for m in M if not m[1].startswith('SN Ia')],key=lambda m:m[3])[:45]+sorted([m for m in M if m[1]=='SN Ia' and m[2]>.03],key=lambda m:m[3])[:12]
q="select s.name,s.source_id from gaiadr4.science_alerts s join gaiadr4.all_source_flags f on s.source_id=f.source_id where f.has_epoch_xp='true' and s.name in ("+','.join(f"'{s[0]}'" for s in P)+")"
for _ in range(25):
    try:
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=60)
        if r.status_code==200:break
        print(r.text[-160:])
    except Exception as e:print(repr(e)[:70])
    time.sleep(3)
S={x['name']:x['source_id'] for x in csv.DictReader(io.StringIO(r.text))}
def dl(m):
    if m[0] not in S:return m,'noxp'
    for _ in range(2):
        try:
            r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='EPOCH_SPECTRUM_XP',ID='Gaia DR4 '+S[m[0]],RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='votable'),timeout=60)
            if r.status_code==200:open(f'gctl/{m[0]}.votable','wb').write(r.content);return m,len(r.content)
        except Exception:pass
    return m,'fail'
with X(4) as p:o=list(p.map(dl,P))
w=csv.writer(open('gctl.csv','w',newline=''))
for m,x in o:print(m,x);(w.writerow(m) if isinstance(x,int) else 0)
