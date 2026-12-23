"""NOIRLab Astro Data Archive: calibrated DECam single exposures with centres near a star, one year at a time -> nl_<X>_<year>.json"""
import os,requests,json,sys,math,time
from concurrent.futures import ThreadPoolExecutor
from getgaia import S
def q(a):
    k,y=a;ra,de=S[k];b=1.15;c=b/math.cos(math.radians(de))
    j={"outfields":["md5sum","archive_filename","original_filename","proc_type","prod_type","instrument","caldat","dateobs_center","ifilter","exposure","ra_center","dec_center","proposal","release_date","filesize"],
       "search":[["instrument","decam"],["proc_type","instcal"],["prod_type","image"],["ra_center",ra-c,ra+c],["dec_center",de-b,de+b],["caldat",f"{y}-01-01",f"{y}-12-31"]]}
    for i in range(3):
        try:
            r=requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=file&limit=5000",json=j,timeout=50)
            if r.status_code==200: d=r.json()[1:];json.dump(d,open(f"nl_{k}_{y}.json","w"));return k,y,len(d)
            e=r.text[:150]
        except Exception as x: e=repr(x)[:100]
        time.sleep(3)
    return k,y,"FAILED",e
with ThreadPoolExecutor(4) as p:
    for x in p.map(q,[(k,y) for k in sys.argv[1] for y in range(2012,2027) if not os.path.exists(f"nl_{k}_{y}.json")]): print(*x,flush=True)
