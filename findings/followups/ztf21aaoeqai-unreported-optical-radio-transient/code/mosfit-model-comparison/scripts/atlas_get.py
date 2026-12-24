import requests,env,json,time
h={'Authorization':'Token '+env.token('ATLAS_TOKEN'),'Accept':'application/json'}
t=json.load(open('data/atlas_tasks.json')); end=time.time()+7200; left={i:x for i,x in enumerate(t)}
while left and time.time()<end:
    for i in list(left):
        r=requests.get(left[i][2],headers=h,timeout=40).json()
        if r.get('finishtimestamp'):
            open(f'data/atlas_{i}.txt','w').write(requests.get(r['result_url'],headers=h,timeout=60).text if r.get('result_url') else 'NORESULT '+str(r.get('error_msg'))); print('done',i,r.get('error_msg')); del left[i]
        else: s=(i,r.get('starttimestamp'),r.get('queuepos'))
    if left: time.sleep(45)
print('left',[(k) for k in left], s if left else '')
