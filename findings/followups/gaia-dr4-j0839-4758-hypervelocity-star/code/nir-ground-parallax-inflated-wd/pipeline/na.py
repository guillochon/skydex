import requests,json
b='https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000'
q={"outfields":["archive_filename","dateobs_center","ifilter","exposure","proc_type","prod_type","proposal","ra_center","dec_center","md5sum","url"],"search":[["ra_center",128.4,131.5],["dec_center",-49.05,-46.9],["instrument","decam"]]}
r=requests.post(b,json=q,timeout=55);print(r.status_code,r.text[:200] if r.status_code!=200 else '')
d=r.json()[1:];json.dump(d,open('na.json','w'))
s={}
for x in d:
    k=(str(x['dateobs_center'])[:10],(x['ifilter'] or '')[:6],x['proposal'],x['proc_type'],x['prod_type']);s.setdefault(k,[]).append(x['exposure'] or 0)
for k in sorted(s): print(*k,len(s[k]),max(s[k]))
