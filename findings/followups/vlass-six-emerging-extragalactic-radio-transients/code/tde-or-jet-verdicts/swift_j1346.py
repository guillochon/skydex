import pyvo,requests,re,os,glob,numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.time import Time;from astropy.io import fits;from concurrent.futures import ThreadPoolExecutor as X
from targets import T
n='J1346';ra,de=T[n]
t=pyvo.dal.TAPService('https://heasarc.gsfc.nasa.gov/xamin/vo/tap').run_sync(f"select obsid,start_time,ra,dec,xrt_expo_pc from swiftmastr where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},.25))").to_table()
def f(r):
    o=str(r['obsid']);d=Time(float(r['start_time']),format='mjd').datetime;u=f'https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/{d.year}_{d.month:02d}/{o}/xrt/event/'
    ev=re.findall(r'>(sw\w+xpcw3po_cl\.evt\.gz)<',requests.get(u,timeout=30).text);z=[]
    for e in ev:
        p='xray/'+e;open(p,'wb').write(requests.get(u+e,timeout=60).content);h=fits.open(p);q=h[1].data;w=h[1].header
        k=[i for i in range(1,60) if w.get(f'TTYPE{i}') in('X','Y')];X0=(q['X']-w[f'TCRPX{k[0]}'])*w[f'TCDLT{k[0]}'];Y0=(q['Y']-w[f'TCRPX{k[1]}'])*w[f'TCDLT{k[1]}'];rr,dd=w[f'TCRVL{k[0]}'],w[f'TCRVL{k[1]}']
        a=(ra-rr)*np.cos(np.radians(de));b=de-dd;s=np.hypot(X0-a,Y0-b)*3600;m=(q['PI']>=30)&(q['PI']<1000);z.append((str(d)[:10],round(np.hypot(a,b)*60,1),'exp',round(w['EXPOSURE']),'N<40as',int(((s<40)&m).sum()),'bkg %.2f'%(((s>80)&(s<240)&m).sum()*40**2/(240**2-80**2))))
    return o,z
with X(4) as p:
    for o in p.map(f,t):print(*o)
