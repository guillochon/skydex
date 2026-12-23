import requests,os
from concurrent.futures import ThreadPoolExecutor
from getgaia import S
from astropy.io import fits
def g(a):
    k,v=a;f=f"dss/{k}_{v}.fits"
    if not os.path.exists(f):
        try:
            r=requests.get("https://archive.stsci.edu/cgi-bin/dss_search",params=dict(v=v,r=S[k][0],d=S[k][1],e="J2000",h=20,w=20,f="fits",c="none"),timeout=70)
            if r.content[:6]!=b"SIMPLE": return k,v,r.status_code,r.text[:80].replace("\n"," ")
            open(f,"wb").write(r.content)
        except Exception as e: return k,v,repr(e)[:80]
    h=fits.getheader(f);return k,v,h.get("SURVEY"),h.get("DATE-OBS"),h.get("PLATEID"),h.get("EMULSION"),h.get("FILTER"),h.get("EXPOSURE"),h["NAXIS1"]
print(*ThreadPoolExecutor(4).map(g,[(k,v) for k in "ACB" for v in ("poss2ukstu_blue","poss2ukstu_red","poss2ukstu_ir","poss1_red","quickv","poss1_blue")]),sep="\n")
