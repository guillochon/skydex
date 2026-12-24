"""Step 1. Run in an empty folder: finding's Zenodo code (to zen/), SPM4 and Gaia DR4 around the target, dwarf colour table."""
import io,zipfile,requests
ra,de=185.436370,-52.343030;H={'User-Agent':'python'}
get=lambda u,**p:requests.get(u,params=p,timeout=110,headers=H)
zipfile.ZipFile(io.BytesIO(get('https://zenodo.org/api/records/25217392/files/UCAC2_9255556_code.zip/content').content)).extractall('zen')
open('spm4.tsv','wb').write(get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',**{'-source':'I/320','-c':f'{ra}{de:+}','-c.rm':90,'-out.max':200000,'-out':'SPMID,RAJ2000,DEJ2000,e_RAJ2000,e_DEJ2000,pmRA,pmDE,e_pmRA,e_pmDE,Epoch,N1,N2,Nc,Vmag'}).content)
q=f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},1.5)) and phot_g_mean_mag<14.5"
open('gaia4.csv','wb').write(get('https://gea.esac.esa.int/tap-server/tap/sync',REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q).content)
open('mam.txt','wb').write(get('https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt').content)
