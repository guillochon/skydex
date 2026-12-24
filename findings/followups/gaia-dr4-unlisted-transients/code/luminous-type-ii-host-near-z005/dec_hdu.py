import json,math,requests,os,re
from concurrent.futures import ThreadPoolExecutor as X
j=[x for x in json.load(open('nl.json')) if x['instrument']=='decam' and '2025'>x['caldat']]
j=[x for x in j if math.hypot((x['ra_center']-310.40786)*.4801,x['dec_center']+61.31368)<1.05 and x['ifilter'][0] in 'griz' and 'N395' not in x['ifilter']]
# one processing version per exposure: newest archive name
b={}
for x in j:
    k=re.search(r'c4d_\d+_\d+',x['archive_filename']).group();b.setdefault(k,[]).append(x)
sel=[sorted(v,key=lambda x:x['archive_filename'])[-1] for v in b.values()]
def q(x):
    for a in range(3):
        try:
            r=requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=hdu&limit=100",json={"outfields":["md5sum","hdu:hdu_idx","hdu:ra_center","hdu:dec_center"],"search":[["md5sum",x['md5sum'],"exact"]]},timeout=40).json()[1:]
            break
        except Exception as e:r=[]
    for h in r:
        ra,de=h["hdu:ra_center"],h["hdu:dec_center"]
        if ra and abs((ra-310.40786)*.4801)<.149 and abs(de+61.31368)<.0745:return dict(x,hdu=h["hdu:hdu_idx"],n=len(r))
    return dict(x,hdu=None,n=len(r))
with X(6) as p:o=list(p.map(q,sel))
json.dump(o,open('dec.json','w'))
for x in sorted(o,key=lambda x:x['caldat']):print(x['caldat'],x['ifilter'][0],x['hdu'],x['n'],x['archive_filename'].split('/')[-1])
