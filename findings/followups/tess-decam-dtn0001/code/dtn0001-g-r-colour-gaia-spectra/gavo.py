import requests,sys,time
n,ra,de=sys.argv[1:4];t0=time.time()
r=requests.post('https://dc.g-vo.org/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',MAXREC='4000',QUERY=f"SELECT source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,flux,flux_error FROM gdr3spec.withpos WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{de},0.17)) AND phot_g_mean_mag<17.7"),timeout=100)
open(f'gavo_{n}.vot','wb').write(r.content);print(n,r.status_code,len(r.content),r.text[:300] if len(r.content)<3000 else '',time.time()-t0)
