import pyvo
t=pyvo.dal.TAPService('https://heasarc.gsfc.nasa.gov/xamin/vo/tap').run_sync("select * from swiftmastr where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',16.959277,27.314787,0.25))").to_table();t.write('raw/swiftmastr.ecsv',overwrite=True,format='ascii.ecsv')
import requests,re
from astropy.table import Table
t=Table.read('raw/swiftmastr.ecsv',format='ascii.ecsv');t.sort('start_time')
from astropy.time import Time
for r in t:
    if not str(r['obsid']).startswith(('00014868','00097')):continue
    d=Time(float(r['start_time']),format='mjd').datetime
    o=str(r['obsid']);f=f'sw{o}xpcw3po_cl.evt.gz'
    for ym in{f'{d.year}_{d.month:02d}'}:
        u=f'https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/{ym}/{o}/xrt/event/'
        x=requests.get(u,timeout=30);ev=re.findall(r'>(sw\w+xpcw\dpo_cl\.evt\.gz)<',x.text)
        for e in ev:
            q=requests.get(u+e,timeout=60);open('xrt/'+e,'wb').write(q.content)
        u2=u.replace('event/','products/');ex=re.findall(r'>(sw\w+xpcw3po_ex\.img\.gz)<',requests.get(u2,timeout=30).text)
        for e in ex:open('xrt/'+e,'wb').write(requests.get(u2+e,timeout=60).content)
        print(o,ym,x.status_code,ev,ex,flush=True)
