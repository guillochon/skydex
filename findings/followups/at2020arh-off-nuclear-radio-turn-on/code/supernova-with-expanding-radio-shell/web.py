import requests
from concurrent.futures import ThreadPoolExecutor as X
Q="where contains(point('ICRS',ra,dec),circle('ICRS',359.7394,18.2158,%s))=1"
C="mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1flux,w1sigflux,w2flux,w2sigflux,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,nb,na"
T='https://irsa.ipac.caltech.edu/TAP/sync'
S="select p.objid,p.ra,p.dec,p.type,p.modelMag_u u,p.modelMag_g g,p.modelMag_r r,p.modelMag_i i,p.modelMag_z z,p.petroR50_r r50,p.expAB_r ab,p.expPhi_r phi,p.raErr,p.decErr,p.extinction_r ar,p.mjd,s.z zs,s.zerr,s.class cl from photoprimary p left join specobj s on s.bestobjid=p.objid where p.ra between 359.72 and 359.76 and p.dec between 18.195 and 18.235 and p.modelMag_r<22"
J=[('raw/ztfmeta.csv','https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',dict(POS='359.739042,18.215512',ct='csv',COLUMNS='filefracday,obsjd,filtercode,field,ccdid,qid,seeing,maglimit,infobits')),
('raw/ztfref.csv','https://irsa.ipac.caltech.edu/ibe/search/ztf/products/ref',dict(POS='359.739042,18.215512',ct='csv')),
('raw/neowise.csv',T,dict(QUERY=f'select {C} from neowiser_p1bs_psd '+Q%'0.001',FORMAT='csv')),
('raw/neowise_field.csv',T,dict(QUERY=f'select {C} from neowiser_p1bs_psd '+Q%'0.06',FORMAT='csv')),
('raw/allwise_mep.csv',T,dict(QUERY='select mjd,w1mpro_ep,w1sigmpro_ep,w2mpro_ep,w2sigmpro_ep,w1flux_ep,w1sigflux_ep,w2flux_ep,w2sigflux_ep from allwise_p3as_mep '+Q%'0.001',FORMAT='csv')),
('raw/sdss.csv','https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',dict(cmd=S,format='csv'))]
def f(a):
    n,u,p=a
    try:
        r=requests.get(u,params=p,timeout=600);open(n,'w',encoding='utf8',newline='').write(r.text);return n,r.status_code,r.text.count('\n'),r.text[:200]
    except Exception as e:return n,repr(e)[:200]
with X(6) as p:
    for o in p.map(f,J):print(o,flush=True)
