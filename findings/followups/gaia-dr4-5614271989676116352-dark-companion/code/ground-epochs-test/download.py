"""Fetches the Gaia DR4 field table, the images and the Pan-STARRS1 detections (about 0.4 GB). Run order: download, measure, tie, tie_ps1, epochs, then the fits.
VVVX and VPHAS+ product names are listed in target_images.csv; the two April 2024 DECam frames need only chip 8."""
import csv,os,requests
RA,DE=115.385236,-25.048775
def save(n,u,**k):
    r=requests.request('POST' if 'data' in k else 'GET',u,timeout=300,**k);r.raise_for_status();open(n,'wb').write(r.content);print(n,len(r.content))
os.makedirs('cut',exist_ok=True)
save('field.csv','https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe,tentative_parallax_bias from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DE},0.08)) and phot_g_mean_mag<20.5"))
save('ps1_det.csv','https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv',params=dict(ra=RA,dec=DE,radius=0.06,pagesize=50000,columns='objID,obsTime,filterID,ra,dec,raErr,decErr,psfFlux,psfFluxErr,psfQfPerfect,airMass,imageID,infoFlag2,skyCellID'.split(',')))
for n,x in(('c4d_170118_050508_ooi_Y_v1',30),('c4d_170118_050608_ooi_z_v1',30),('c4d_170118_050707_ooi_i_v1',30),('c4d_170120_050712_ooi_r_v1',30),('c4d_170125_050638_ooi_g_v1',30)):
    save(f'cut/{n}.fits','https://datalab.noirlab.edu/svc/cutout',params=dict(col='',siaRef=n+'.fits.fz',extn=x,POS=f'{RA},{DE}',SIZE='0.16,0.14'))
for n,m in(('c4d_240422_235015_ooi_r_v1','0a7bcca4c98ba211c1b8087a483d6346'),('c4d_240423_024613_ooi_z_v1','f518199169f8973b40eaf8bcfb380910')):
    save(f'cut/{n}.fits',f'https://astroarchive.noirlab.edu/api/retrieve/{m}/',params=dict(hdus='0,8'))
for r in csv.DictReader(open('target_images.csv')):
    if r['survey'] in('vphas','vvvx'):
        i=r['image'];d=i.split('ADP_')[1];save(f'cut/{i}.fits','https://dataportal.eso.org/dataPortal/soda/sync',params=dict(ID=f'ADP.{d[:13]}:{d[13:15]}:{d[15:17]}.{d[18:]}',CIRCLE=f'{RA} {DE} 0.06'))
