"""Queue ATLAS forced photometry for every row of targets.csv, on difference and on reduced images; poll; save lc/<name>_<mode>.csv."""
import os,time,re,requests,pandas as pd
tok=os.environ["ATLAS_TOKEN"]
H={"Authorization":f"Token {tok}","Accept":"application/json"};B="https://fallingstar-data.com/forcedphot"
os.makedirs("lc",exist_ok=True);P={}
def req(m,u,**k):
    for i in range(200):
        try:
            r=requests.request(m,u,headers=H,timeout=120,**k)
            if r.status_code==429:
                w=re.search(r"(\d+) sec",r.text);time.sleep(int(w[1])+1 if w else 30);continue
            if r.status_code<500: return r
        except requests.RequestException: pass
        time.sleep(20)
def poll():
    for k,u in list(P.items()):
        j=req("GET",u).json()
        if j.get("finishtimestamp"):
            if j.get("result_url"):
                t=req("GET",j["result_url"]).text;open(f"lc/{k}.csv","w").write(t);print(k,"rows",t.count("\n")-1,flush=True)
            else: print(k,"ERROR",j.get("error_msg"),flush=True)
            req("DELETE",u);del P[k]
T=pd.read_csv("targets.csv")
T["o"]=[0 if n=="star" else 1 if n<"comp08" else 2 if n[0]=="r" else 3 for n in T.name]
for _,t in T.sort_values(["o","name"]).iterrows():
    for mode in ("reduced","diff"):
        k=f"{t['name']}_{mode}"
        if os.path.exists(f"lc/{k}.csv"): continue
        r=req("POST",B+"/queue/",data=dict(ra=t.ra,dec=t.dec,mjd_min=57000,send_email=False,use_reduced=mode=="reduced"))
        if r.status_code==201: P[k]=r.json()["url"];print(k,"queued",flush=True)
        else: print(k,r.status_code,r.text[:200],flush=True)
while P: time.sleep(20);poll()
print("DONE")
