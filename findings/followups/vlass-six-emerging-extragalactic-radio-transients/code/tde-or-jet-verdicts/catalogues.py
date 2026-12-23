import pyvo,requests,warnings,re;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as X
from targets import T
def viz(n):
    r,d=T[n]
    V='VIII/65/nvss,VIII/92/first14,J/A+A/659/A1/main,J/A+A/682/A34/erass1-m,J/A+A/682/A34/erass1-s,J/A+A/588/A103/cat2rxs,IX/69/summary,IX/57/csc2master,IX/58/2sxps,J/other/PASA/38.58/gausscut,VIII/90/tgssadr,V/154/sdss16,VII/292/north,VII/292/south,I/355/gaiadr3,J/ApJS/267/31,J/ApJS/234/23'
    x=requests.get('https://vizier.cds.unistra.fr/viz-bin/asu-tsv',params={'-source':V,'-c':f'{r} {d:+}','-c.rs':'20','-out.max':'4','-out.add':'_r','-out':'**'},timeout=100).text
    open(f'cat/{n}_viz.tsv','w',encoding='utf8').write(x)
    o=[]
    for b in x.split('#RESOURCE=')[1:]:
        nm=re.search(r'#Name: (\S+)',b);L=[l for l in b.split('\n') if l and l[0]!='#'];o.append((nm and nm[1],len(L)-3))
    return n,'viz',o
def ned(n):
    r,d=T[n]
    x=requests.get('https://ned.ipac.caltech.edu/cgi-bin/objsearch',params=dict(search_type='Near Position Search',in_csys='Equatorial',in_equinox='J2000.0',lon=f'{r}d',lat=f'{d}d',radius=.2,of='ascii_bar'),timeout=90).text
    return n,'ned',[l[:150] for l in x.split('\n') if re.match(r'\d+\|',l)]
def tap(u,q,tag,n):
    try:
        t=pyvo.dal.TAPService(u).run_sync(q,maxrec=3000).to_table();t.write(f'cat/{n}_{tag}.ecsv',overwrite=True,format='ascii.ecsv');return n,tag,len(t),(str(dict(zip(t.colnames,t[0])))[:900] if 0<len(t)<30 else '')
    except Exception as e:return n,tag,str(e)[:200]
J=[]
for n,(r,d) in T.items():
    J+=[(viz,n),(ned,n)]
    cc=lambda rad,a='ra',b='dec':f"1=CONTAINS(POINT('ICRS',{a},{b}),CIRCLE('ICRS',{r},{d},{rad}))"
    DL='https://datalab.noirlab.edu/tap'
    J+=[(tap,DL,f"select * from desi_dr1.zpix where q3c_radial_query(mean_fiber_ra,mean_fiber_dec,{r},{d},0.001)",'desi',n),
        (tap,DL,f"select t.ra,t.dec,t.type,t.shape_r,t.sersic,t.mag_g,t.mag_r,t.mag_i,t.mag_z,t.mag_w1,t.mag_w2,t.mag_w3,t.mag_w4,t.ls_id from ls_dr10.tractor t where q3c_radial_query(t.ra,t.dec,{r},{d},0.002)",'ls',n),
        (tap,DL,f"select p.* from ls_dr10.photo_z p join ls_dr10.tractor t on p.ls_id=t.ls_id where q3c_radial_query(t.ra,t.dec,{r},{d},0.0005)",'lsz',n)]
    H='https://heasarc.gsfc.nasa.gov/xamin/vo/tap'
    for m,rad in(('swiftmastr',.25),('xmmmaster',.25),('chanmaster',.25),('numaster',.2)):J.append((tap,H,f"select * from {m} where {cc(rad)}",m,n))
    C='https://casda.csiro.au/casda_vo_tools/tap'
    for m in('racs_low2_v02','racs_mid_components_v01','racs_high_components_v01','racs_dr1_gaussians_galacticcut_v2021_08_v02'):J.append((tap,C,f"select * from AS110.{m} where {cc(.9)}",m,n))
    J.append((tap,C,f"select obs_id,filename,dataproduct_subtype,t_min,t_exptime,em_min,em_max,quality_level,obs_release_date,access_url,obs_collection from ivoa.obscore where 1=CONTAINS(POINT('ICRS',{r},{d}),s_region) and dataproduct_type='cube'",'casda',n))
    J.append((tap,'https://vo.astron.nl/tap',f"select * from lotss_dr3.main_sources where {cc(.9)}",'lotss3',n))
def go(a):
    try:return a[0](*a[1:])
    except Exception as e:return a[-1],repr(e)[:150]
with X(10) as p:
    for o in p.map(go,J):print(o,flush=True)
