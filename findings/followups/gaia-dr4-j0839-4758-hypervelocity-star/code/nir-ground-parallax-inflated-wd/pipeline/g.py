import requests,sys
def tap(q,f):
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=900)
    open(f,'w',encoding='utf8').write(r.text);print(f,r.status_code,len(r.text),r.text[:300].replace('\n',' | '))
if __name__=='__main__':
    tap("select * from gaiadr4.gaia_source where source_id=5329230094152932864",'gaia_target.csv')
    tap("select source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ref_epoch from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(129.96091,-47.974965,0.17))",'gaia_field.csv')
    tap("select table_name from tap_schema.tables where table_name like 'gaiadr4%'",'tabs.csv')
