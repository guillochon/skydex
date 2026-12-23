import requests,io
q="""select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag as gmag,bp_rp from gaiadr3.gaia_source where 1=contains(point(ra,dec),circle(189.1955903,43.8215145,3.0)) and phot_g_mean_mag between 18.5 and 20.25 and bp_rp<0.5 and parallax_over_error>3 and phot_g_mean_mag+5*log10(parallax/100)>10"""
r=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=100);open("wd.csv","w").write(r.text);print(r.text.count("\n"),r.text[:200])
