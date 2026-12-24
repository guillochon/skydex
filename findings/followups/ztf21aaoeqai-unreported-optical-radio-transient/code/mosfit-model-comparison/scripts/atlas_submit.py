import requests,env,json
h={'Authorization':'Token '+env.token('ATLAS_TOKEN'),'Accept':'application/json'}
out=[]
for a,b in ((57300,59000),(59000,59600),(59600,61500)):
    r=requests.post('https://fallingstar-data.com/forcedphot/queue/',headers=h,data=dict(ra=env.RA,dec=env.DEC,mjd_min=a,mjd_max=b,use_reduced=False,send_email=False),timeout=60)
    print(a,b,r.status_code,r.json().get('url')); out.append([a,b,r.json().get('url')])
json.dump(out,open('data/atlas_tasks.json','w'))
