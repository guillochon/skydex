"""Queue ATLAS difference-image forced photometry for targets.csv, at most 6 jobs waiting at once. -> lc/<name>_diff.csv"""
import os,time,re,requests,pandas as pd
tok=[l.split("=",1)[1].strip().strip('"') for l in open(os.environ["SKYDEX_ENV"]) if l.startswith("ATLAS_TOKEN")][0]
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
        r=req("GET",u)
        if r.status_code==404: print(time.strftime("%H:%M"),k,"vanished from the queue; resubmitting",flush=True);del P[k];Q.insert(0,T[T["name"]==k].iloc[0]);continue
        j=r.json()
        if j.get("finishtimestamp"):
            if j.get("result_url"):
                t=req("GET",j["result_url"]).text;open(f"lc/{k}_diff.csv","w").write(t);print(time.strftime("%H:%M"),k,"rows",t.count("\n")-1,flush=True)
            else: print(k,"ERROR",j.get("error_msg"),flush=True)
            req("DELETE",u);del P[k]
T=pd.read_csv("targets.csv")
def pr(n): return (0 if n in ("C_comp0","C_comp1") else 1 if n[0]=="C" else 2 if "ring" in n else 3,n)
Q=[T.iloc[i] for i in sorted(range(len(T)),key=lambda i:pr(T["name"][i])) if not os.path.exists(f"lc/{T["name"][i]}_diff.csv")]
J=[];u=B+"/queue/"
while u: r=req("GET",u).json();J+=r["results"];u=r.get("next")
for j in J:      # adopt jobs of ours that are still queued
    for t in list(Q):
        if abs(j["ra"]-t.ra)<1e-4 and abs(j["dec"]-t.dec)<1e-4 and not j["use_reduced"]: P[t["name"]]=j["url"];Q=[q for q in Q if q["name"]!=t["name"]];print("adopted",t["name"],flush=True)
SKIP={"B_comp1","B_comp2","B_ring2","A_comp4","A_comp5","A_comp6","A_comp7","C_ring1","B_comp3","B_comp4"};Q=[q for q in Q if q["name"] not in SKIP]
while Q or P:
    while Q and len(P)<6:
        t=Q.pop(0);r=req("POST",B+"/queue/",data=dict(ra=t.ra,dec=t.dec,mjd_min=57000,send_email=False,use_reduced=False))
        if r.status_code==201: P[t["name"]]=r.json()["url"];print(time.strftime("%H:%M"),t["name"],"queued",flush=True)
        else: print(t["name"],r.status_code,r.text[:200],flush=True);Q.append(t);time.sleep(60)
    time.sleep(20);poll()
print("DONE")
