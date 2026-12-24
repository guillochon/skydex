"""Control: DR4 astrometric+velocity orbits of other giants with low-mass (so faint) companions. a0(mas)/a1(AU) is a parallax free of the zero-point."""
import requests,io,pandas as pd,numpy as np
c='source_id period period_error eccentricity inclination inclination_error semi_major_axis semi_major_axis_error semi_amplitude_primary semi_amplitude_primary_error parallax parallax_error significance'.split()
q="select "+','.join('n.'+k for k in c)+""",g.phot_g_mean_mag,g.bp_rp from gaiadr4.nss_two_body_orbit as n join gaiadr4.gaia_source as g on g.source_id=n.source_id where n.solution_type='AstroSpectroSB1' and g.phot_g_mean_mag between 9 and 13.5 and n.semi_amplitude_primary > 25*n.semi_amplitude_primary_error and n.semi_major_axis > 25*n.semi_major_axis_error and n.parallax between 0.2 and 1.6 and g.bp_rp > 0.95"""
def get():
    x=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=110).text
    if not x.startswith('source_id'):print([l for l in x.splitlines() if 'not' in l.lower() or 'error' in l.lower()][-6:]);raise SystemExit
    open('orbplx_raw.csv','w').write(x)
import os
if not os.path.exists('orbplx_raw.csv') or open('orbplx_raw.csv').read(9)!='source_id':get()
d=pd.read_csv('orbplx_raw.csv');d.columns=c+['g','c'];P=d.period/365.25;si=np.sin(np.radians(d.inclination));b=np.sqrt(1-d.eccentricity**2)
d['a1']=d.semi_amplitude_primary*P*b/si/(2*np.pi*4.740470);d['po']=d.semi_major_axis/d.a1;f=d.a1**3/P**2
rel=np.sqrt((d.semi_major_axis_error/d.semi_major_axis)**2+(d.semi_amplitude_primary_error/d.semi_amplitude_primary)**2+(d.period_error/d.period)**2*0+(np.radians(d.inclination_error)/np.tan(np.radians(d.inclination)))**2);d['poe']=d.po*rel;d['f']=f
M=np.full(len(d),.5)
for _ in range(80):M=(f*(M+1.2)**2)**(1/3)
d['m2']=M;d['MG']=d.g+5*np.log10((d.parallax+.06)/100);d['diff']=d.po-d.parallax;d['de']=np.hypot(d.poe,d.parallax_error)
print(len(d));k=(d.MG<2.2)&(d.de<.03)
for lo,hi in((0,.35),(.35,.6),(.6,.8),(.8,1.1),(1.1,1.6),(1.6,9)):
    q=d[k&d.m2.between(lo,hi)]
    if len(q)<4:print(lo,hi,len(q));continue
    w=1/(q.de**2+.01**2);print(f'M2 {lo}-{hi}: n {len(q)} median diff {q["diff"].median():.4f} wmean {np.average(q["diff"],weights=w):.4f} +- {1/np.sqrt(w.sum()):.4f} sd of (diff-med)/err {(1.4826*((q["diff"]-q["diff"].median())/q.de).abs().median()):.2f}')
q=d[k&(d.m2<.8)];print('faint companions: fraction with diff<.024+... z',((q['diff']-.024)/q.de).describe().round(2).to_dict());print('rows:',len(q),'plx err',q.de.median())
d[k&(d.m2<.35)][['source_id','g','parallax','po','diff','de','m2']].rename(columns={'po':'orbital_parallax','diff':'difference','de':'error','m2':'companion_mass'}).round(4).to_csv('parallax_control_giants.csv',index=False)
t=d[d.source_id==5369309453349923456];print(t[['po','poe','parallax','diff','de','f','m2']].round(4).to_string())
