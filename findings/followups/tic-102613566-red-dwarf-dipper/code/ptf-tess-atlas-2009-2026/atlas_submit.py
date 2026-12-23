"""Queue ATLAS forced photometry (difference images; also reduced images for the star and three comparisons), at most 3 jobs at a time; save lc/<name>_<mode>.csv.
usage: ATLAS_TOKEN in the environment or in the .env file given as argument"""
import os,sys,time,re,requests,pandas as pd
tok=os.environ.get("ATLAS_TOKEN") or [l.split("=",1)[1].strip().strip('"') for l in open(sys.argv[1]) if l.startswith("ATLAS_TOKEN=")][0]
H={"Authorization":f"Token {tok}","Accept":"application/json"};B="https://fallingstar-data.com/forcedphot"
os.makedirs("lc",exist_ok=True);P={}
def req(m,u,**k):
    for i in range(200):
        try:
            r=requests.request(m,u,headers=H,timeout=120,**k)
            if r.status_code==429:
                w=re.search(r"(\d+) sec",r.text);time.sleep(int(w[1])+1 if w else 30);continue
            if r.status_code<500:return r
        except requests.RequestException:pass
        time.sleep(20)
    raise SystemExit("server unreachable")
def poll():
    for k,u in list(P.items()):
        j=req("GET",u).json()
        if j.get("finishtimestamp"):
            if j.get("result_url"):
                t=req("GET",j["result_url"]).text;open(f"lc/{k}.csv","w").write(t);print(k,"rows",t.count("\n")-1,flush=True)
            else:print(k,"ERROR",j.get("error_msg"),flush=True)
            req("DELETE",u);del P[k]
T=pd.read_csv("targets.csv").set_index("name")
Q=[("star","diff"),("star","reduced")]+[(n,"diff") for n in ["near0","ring0","comp00","comp01","comp02","ring1","comp03","comp04","near1","comp05"]]
Q=[(n,m) for n,m in Q if not os.path.exists(f"lc/{n}_{m}.csv")]
# pick up jobs already on the server from an interrupted run
u=B+"/queue/";mine=[]
while u:
    j=req("GET",u).json();mine+=j["results"];u=j.get("next")
for t in sorted(mine,key=lambda t:t["id"]):      # oldest first; later duplicates of our own targets are deleted
    for n in T.index:
        if abs(t["ra"]-T.ra[n])<1e-5 and abs(t["dec"]-T.dec[n])<1e-5:
            m="reduced" if t["use_reduced"] else "diff"
            if (n,m) in Q:P[f"{n}_{m}"]=t["url"];Q.remove((n,m));print(n,m,"adopted",flush=True)
            else:req("DELETE",t["url"]);print(n,m,"duplicate deleted",flush=True)
while Q or P:
    while Q and len(P)<3:
        n,m=Q.pop(0);r=req("POST",B+"/queue/",data=dict(ra=T.ra[n],dec=T.dec[n],mjd_min=57000,send_email=False,use_reduced=m=="reduced"))
        if r.status_code==201:P[f"{n}_{m}"]=r.json()["url"];print(n,m,"queued",flush=True)
        else:print(n,m,r.status_code,r.text[:200],flush=True)
    time.sleep(25);poll()
print("DONE")
