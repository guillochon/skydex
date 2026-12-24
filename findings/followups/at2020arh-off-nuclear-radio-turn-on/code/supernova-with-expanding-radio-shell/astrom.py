import json,numpy as np,requests,io
import pandas as pd,sys;sys.path.insert(0,'scripts')
from vl_an import L,fit
F=json.load(open('raw/vl_field.json'));c=np.cos(np.radians(18.2155))
# all SE3.2 catalogue components within 0.24 deg brighter than ~0.9 mJy, isolated fits, matched to LS DR10 PSF or compact sources
im={e:L(f'vl/se{e}_tt0.fits') for e in('2.2','3.2')}
from scipy.ndimage import maximum_filter
d=np.nan_to_num(im['3.2']['d'],nan=-1);pk=(maximum_filter(d,41)==d)&(d>8e-4);ys,xs=np.where(pk);C=im['3.2']['w'].all_pix2world(xs,ys,0)
o=[]
for r,q in zip(*C):
    f=fit(im['3.2'],r,q,True);g=fit(im['3.2'],r,q)
    if f and .7<f['I']/f['A']<1.4:o.append((r+g['x']/3600/c,q+g['y']/3600,g['A']))
print('radio',len(o));s=' or '.join(f"(ra between {r-.0008:.6f} and {r+.0008:.6f} and dec between {q-.0007:.6f} and {q+.0007:.6f})" for r,q,_ in o)
z=requests.post('https://datalab.noirlab.edu/tap/sync',data=dict(LANG='ADQL',REQUEST='doQuery',QUERY=f"select type,ra,dec,ra_ivar,dec_ivar,mag_r,mag_z,shape_r from ls_dr10.tractor where brick_primary=1 and ({s})",FORMAT='csv'),timeout=100)
t=pd.read_csv(io.StringIO(z.text));t.to_csv('ls/radio_match.csv');M=[]
for r,q,a in o:
    x=(t.ra-r)*c*3600;y=(t.dec-q)*3600;k=np.hypot(x,y);
    if len(k)and k.min()<1.2:j=k.idxmin();M.append((a,-x[j],-y[j],.45*2.35/2.355/ (a/.144)*1.0,t.type[j],t.mag_r[j],t.shape_r[j]))
M=pd.DataFrame(M,columns='mJy dE dN se type r shape'.split()).round(3);print(M.to_string())
print('median radio-optical',M[['dE','dN']].median().round(3).tolist(),'mad',(1.4826*(M[['dE','dN']]-M[['dE','dN']].median()).abs().median()).round(3).tolist(),len(M))
