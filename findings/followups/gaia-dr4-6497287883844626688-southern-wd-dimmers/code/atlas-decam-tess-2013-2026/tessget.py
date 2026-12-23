"""TESSCut 13x13 cutouts for each star and sector -> tess/<X>_<sector>.fits"""
import requests,os,io,zipfile,time
from concurrent.futures import ThreadPoolExecutor
from getgaia import S
os.makedirs("tess",exist_ok=True);J=[]
for k in "BCA":
    ra,de=S[k];R=requests.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={de}&radius=0m",timeout=60).json()["results"];J+=[(k,int(r["sector"])) for r in R]
def g(a):
    k,s=a;f=f"tess/{k}_{s:04d}.fits"
    if os.path.exists(f): return
    ra,de=S[k]
    for i in range(4):
        try:
            r=requests.get(f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={de}&y=13&x=13&units=px&sector={s}",timeout=400)
            if r.content[:2]==b"PK":
                z=zipfile.ZipFile(io.BytesIO(r.content));open(f,"wb").write(z.read(z.namelist()[0]));print(time.strftime("%H:%M:%S"),k,s,round(len(r.content)/1e6,1),flush=True);return
            e=r.text[:100]
        except Exception as x: e=repr(x)[:90]
        time.sleep(8)
    print(k,s,"FAIL",e,flush=True)
with ThreadPoolExecutor(3) as p: list(p.map(g,J))
print("DONE")
