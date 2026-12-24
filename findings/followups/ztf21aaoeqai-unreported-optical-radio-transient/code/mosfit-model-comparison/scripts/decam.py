import requests,re,json,concurrent.futures as cf
RA,DEC=168.66904,-24.86674
def a():
    r=requests.get(f'https://www.legacysurvey.org/viewer/ccds/?ra={RA}&dec={DEC}&layer=ls-dr10&zoom=14&ralo={RA-.001}&rahi={RA+.001}&declo={DEC-.001}&dechi={DEC+.001}',timeout=50); return 'viewer',r.status_code,r.text[:400]
def b():
    r=requests.post('https://astroarchive.noirlab.edu/api/sia/voimg',timeout=5); return 'x',r.status_code,''
def c():
    r=requests.get(f'https://astroarchive.noirlab.edu/api/sia/vohdu?POS={RA},{DEC}&SIZE=0.02&VERB=3&FORMAT=ALL&limit=3000&format=json',timeout=500); 
    try: j=r.json()
    except Exception: return 'sia',r.status_code,r.text[:300]
    rows=[x for x in j if isinstance(x,dict) and 'dateobs_center' in x]; open('data/noirlab_sia.json','w').write(json.dumps(j))
    k=sorted({(x.get('dateobs_center','')[:19],x.get('ifilter','')[:2],x.get('exposure'),x.get('instrument'),x.get('proc_type'),x.get('prod_type'),x.get('proposal')) for x in rows},key=str)
    return 'sia',r.status_code,(len(j),list(j[-1].keys())[:40] if rows==[] else k)
for f in (c,):
    try: print(*f(),sep='\n')
    except Exception as e: print('ERR',repr(e)[:200])
