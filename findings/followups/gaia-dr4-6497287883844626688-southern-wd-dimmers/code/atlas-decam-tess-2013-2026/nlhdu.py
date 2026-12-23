"""For each unique exposure near a star, find the CCD extension that contains it. usage: nlhdu.py X -> hdu_<X>.json"""
import sys,json,glob,requests,math,time,os
from concurrent.futures import ThreadPoolExecutor
from getgaia import S
k=sys.argv[1];ra,de=S[k];cd=math.cos(math.radians(de))
E={}
for f in glob.glob(f"nl_{k}_*.json"):
    for r in json.load(open(f)):
        if math.hypot((r["ra_center"]-ra)*cd,r["dec_center"]-de)<1.13: E.setdefault(r["dateobs_center"],[]).append(r)
O=json.load(open(f"hdu_{k}.json")) if os.path.exists(f"hdu_{k}.json") else {}
def q(t):
    r=sorted(E[t],key=lambda r:r["archive_filename"])[-1]
    for i in range(2):
        try:
            x=requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=hdu&limit=100",json={"outfields":["md5sum","hdu:hdu_idx","hdu:ra_center","hdu:dec_center"],"search":[["md5sum",r["md5sum"],"exact"]]},timeout=25)
            H=x.json()[1:];b=[(max(abs((h["hdu:ra_center"]-ra)*cd)/.149,abs(h["hdu:dec_center"]-de)/.0745),h["hdu:hdu_idx"]) for h in H if h["hdu:ra_center"]]
            m=min(b) if b else (9,None);return t,dict(r,hdu=m[1],edge=m[0],nh=len(H))
        except Exception as e: err=repr(e)[:80]
    return t,err
T=[t for t in sorted(E) if t not in O];t0=time.time()
with ThreadPoolExecutor(5) as p:
    for t,o in p.map(q,T):
        if isinstance(o,dict): O[t]=o;json.dump(O,open(f"hdu_{k}.json","w"))
json.dump(O,open(f"hdu_{k}.json","w"));print(k,"exposures",len(E),"done",len(O),"on chip",sum(o["edge"]<1 for o in O.values()),round(time.time()-t0))
