from phot import *
EE={}  # aperture-minus-annulus corrections from the parent table
e=pd.read_csv('../../../../code/macs0416-system6/type6/phot.csv').query('product=="i2d" and method=="base"')
EE=e.groupby('band').ee.first().to_dict()
from concurrent.futures import ThreadPoolExecutor
def go(t):
    n,r=t;sw=n<'f250';px=.03 if sw else .06
    N,R=[Frame(f'cut/{k}.fits',px,20) for k in(n,r)]
    D,Rf,s,sc=diff(N,R,.03 if sw else .06)
    fits.writeto(f'cut/D_{n}_{r}.fits',D.astype('f4'),N.w.to_header(),overwrite=True)
    m=measure(D,Rf,N,.115 if sw else .18,.27,.38,EE[n[:5].upper()],0,n+'-'+r)
    return [x+(s[0],s[1],sc) for x in m]
T=[('f150w_2026','f150w_2025'),('f150w_2026','f150w_2023'),('f150w_2025','f150w_2023'),('f210m_2026','f210m_2023'),('f210m_2026','f210m_2023b'),('f210m_2023b','f210m_2023'),('f300m_2026','f300m_2024'),('f300m_2026','f300m_2024b'),('f300m_2024','f300m_2024b'),('f444w_2026','f444w_2023'),('f444w_2026','f444w_2022'),('f444w_2023','f444w_2022')]
with ThreadPoolExecutor(3) as p:o=sum(p.map(go,T),[])
d=pd.DataFrame(o,columns='pair src nJy scatter nctrl dx dy scale'.split());d.to_csv('jwst_phot.csv',index=False);print(d.round(3).to_string())
