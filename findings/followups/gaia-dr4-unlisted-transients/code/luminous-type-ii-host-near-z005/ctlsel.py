import requests,csv,io,json
def sq(q):
    for u in("https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch","https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"):
        try:
            r=requests.get(u,params=dict(cmd=q,format='json'),timeout=50)
            if r.status_code==200:return r.json()[0]['Rows']
            print(r.status_code,r.text[:200])
        except Exception as e:print(repr(e)[:100])
    return []
o=[]
for lo,hi,n in((.035,.05,4),(.07,.078,3),(.165,.18,4)):
    R=sq(f"select top 40 p.ra,p.dec,s.z,p.modelMag_g as g,p.modelMag_r as r,p.modelMag_z as zz,p.expRad_r as re,p.expAB_r as ab,p.expPhi_r as phi from PhotoObj p join SpecObj s on s.bestObjID=p.objID where s.z between {lo} and {hi} and s.zWarning=0 and p.modelMag_r between 16.4 and 17.3 and p.modelMag_g-p.modelMag_r between 0.35 and {0.62 if lo<.1 else 0.85} and p.expRad_r between {4 if lo<.1 else 2.5} and 9 and p.expAB_r>0.5 and p.dec between 20 and 60 and p.ra between 120 and 250 and p.extinction_r<0.08 and s.class='GALAXY' and p.clean=1")
    print(lo,len(R));o+=[dict(x,grp=lo) for x in R[:n]]
json.dump(o,open('ctl.json','w'));[print({k:round(v,4) for k,v in x.items()}) for x in o]
