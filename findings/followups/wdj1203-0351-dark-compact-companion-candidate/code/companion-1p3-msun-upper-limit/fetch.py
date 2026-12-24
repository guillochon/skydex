import requests,json,time,sys
from concurrent.futures import ThreadPoolExecutor
ra,de=180.863068,-3.864037;H={'User-Agent':'python'}
q=lambda a,b:[a,b]
def noir(a,b,ins='decam'):return ('J','https://astroarchive.noirlab.edu/api/adv_search/find/?limit=2000',dict(outfields=['md5sum','instrument','ifilter','exposure','proc_type','prod_type','ra_center','dec_center','dateobs_min','archive_filename','release_date','filesize'],search=[['instrument',ins],['prod_type','image'],['proc_type','instcal'],['caldat',a,b],['ra_center',ra-1.2,ra+1.2],['dec_center',de-1.1,de+1.1]]))
Y=[('2012-08-01','2014-12-31'),('2015-01-01','2016-12-31'),('2017-01-01','2018-12-31'),('2019-01-01','2020-12-31'),('2021-01-01','2022-06-30'),('2022-07-01','2023-12-31'),('2024-01-01','2024-12-31'),('2025-01-01','2026-12-31')]
eso=lambda qq:('G','https://archive.eso.org/tap_obs/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=qq))
dl=lambda qq:('G','https://datalab.noirlab.edu/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=qq))
J={'field.csv':('P','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"select source_id,ra,dec,ra_error,dec_error,pmra,pmdec,pmra_error,pmdec_error,parallax,phot_g_mean_mag,bp_rp,ruwe from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.25)) and phot_g_mean_mag<21")),
**{f'decam_{k}.json':noir(*y) for k,y in {'1a':('2015-01-01','2015-06-30'),'1b':('2015-07-01','2016-03-31'),'1c':('2016-04-01','2016-12-31'),'3a':('2019-01-01','2019-06-30'),'3b':('2019-07-01','2020-03-31'),'3c':('2020-04-01','2020-12-31')}.items()},
**{f'decam_{i}.json':noir(*y) for i,y in enumerate(Y)},
'eso.csv':eso(f"SELECT instrument_name,obs_collection,dp_id,t_min,t_exptime,dataproduct_type,filter,em_min,s_ra,s_dec,s_fov,access_estsize FROM ivoa.obscore WHERE 1=CONTAINS(POINT('ICRS',{ra},{de}),s_region)"),
'esoraw.csv':eso(f"SELECT instrument,dp_id,exp_start,exposure,filter_path,ra,dec FROM dbo.raw WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.75)) AND dp_cat='SCIENCE'"),
'cadc.csv':('G','https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync',dict(LANG='ADQL',FORMAT='csv',QUERY=f"SELECT o.collection,o.instrument_name,p.dataProductType,p.energy_bandpassName,p.time_bounds_lower,p.time_exposure,o.observationID FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID WHERE 1=CONTAINS(POINT('ICRS',{ra},{de}),p.position_bounds)")),
'mast.json':('P','https://mast.stsci.edu/api/v0/invoke',{'request':json.dumps(dict(service='Mast.Caom.Cone',params=dict(ra=ra,dec=de,radius=0.02),format='json'))}),
'nsc_meas.csv':dl(f"select m.* from nsc_dr2.meas m join nsc_dr2.object o on m.objectid=o.objectid where q3c_radial_query(o.ra,o.dec,{ra},{de},0.0007)"),
'sia.xml':('G','https://datalab.noirlab.edu/sia/calibrated_all',dict(POS=f'{ra},{de}',SIZE='0.01',VERB=3)),
'ps1_det.csv':('G','https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv',dict(ra=ra,dec=de,radius=0.15,pagesize=100000,columns='objID,obsTime,filterID,ra,dec,raErr,decErr,psfFlux,psfFluxErr,psfQfPerfect,airMass,imageID'.split(','))),
'alerce.json':('G','https://api-lsst.alerce.online/object_api/list_objects',dict(survey='lsst',ra=ra,dec=de,radius=3)),
}
def go(k):
    m,u,d=J[k];t=time.time()
    for _ in range(1):
        try:
            r=requests.get(u,params=d,timeout=57,headers=H) if m=='G' else requests.post(u,data=d,timeout=50,headers=H) if m=='P' else requests.post(u,json=d,timeout=50,headers=H)
            open(k,'wb').write(r.content);x=(k,r.status_code,len(r.content),round(time.time()-t),r.text[:100].replace('\n','|'))
            if r.ok:return x
        except Exception as e:x=k,repr(e)[:120]
    return x
if __name__=='__main__':
    with ThreadPoolExecutor(12) as p:
        for r in p.map(go,sys.argv[1:] or J):print(r,flush=True)
