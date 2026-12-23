"""Download the CCD holding each star for every DECam exposure, most useful first -> dc/<X>_<md5>_<hdu>.fits.fz"""
import json,os,requests,time
from concurrent.futures import ThreadPoolExecutor
os.makedirs("dc",exist_ok=True);J=[]
for k in "BAC":
    O=json.load(open(f"hdu_{k}.json"))
    for t,o in O.items():
        if o["edge"]<1.0:
            y=t[:7];p=0 if (k=="B" and y>="2018") else 1 if (k=="A" and "2017-09"<=y and o["ifilter"][:2]!="VR") else 2 if k=="C" and y>"2017-06" else 3 if (k=="A" and o["ifilter"][:2]=="VR" and int(o["dateobs_center"][17:19])<20) else 4 if k!="A" else 5
            J.append((p,t,k,o))
J.sort(key=lambda a:a[:2]);b=[j for j in J if j[0]==5];J=[j for j in J if j[0]<5]+b[::4]   # star A before 2017-09: every 4th frame, as baseline only
def g(a):
    p,t,k,o=a;f=f"dc/{k}_{o['md5sum']}_{o['hdu']+1}.fits.fz"
    if os.path.exists(f): return
    for i in range(3):
        try:
            r=requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{o['md5sum']}/?hdus=0,{o['hdu']+1}",timeout=200)
            if r.content[:6]==b"SIMPLE": open(f+".tmp","wb").write(r.content);os.replace(f+".tmp",f);print(time.strftime("%H:%M:%S"),p,t[:16],k,"ok",flush=True);return
            e=r.text[:80]
        except Exception as x: e=repr(x)[:80]
        time.sleep(5)
    print(p,t[:16],k,"FAIL",e,flush=True)
print("jobs",len(J),{p:sum(j[0]==p for j in J) for p in range(6)},flush=True)
with ThreadPoolExecutor(6) as p: list(p.map(g,J))
print("DONE",flush=True)
