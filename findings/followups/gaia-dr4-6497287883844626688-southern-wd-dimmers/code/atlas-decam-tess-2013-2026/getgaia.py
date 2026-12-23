"""Gaia DR3 sources within 12' of each of the three stars -> gaia_<X>.csv (ESA TAP)"""
import requests,io,pandas as pd
S=dict(A=(358.0135260277558,-54.98346937394618),C=(334.40770398103297,-40.542174078253844),B=(299.55253130517025,-57.45005680749476))
if __name__=="__main__":
    for k,(r,d) in S.items():
        q=f"select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag as g,phot_bp_mean_mag as bp,phot_rp_mean_mag as rp,phot_variable_flag as vf,ruwe,distance(point({r},{d}),point(ra,dec))*3600 as sep from gaiadr3.gaia_source where 1=contains(point(ra,dec),circle({r},{d},0.2))"
        x=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=300)
        t=pd.read_csv(io.StringIO(x.text)).sort_values("sep");t.to_csv(f"gaia_{k}.csv",index=False);print(k,len(t));print(t.head(5)[["source_id","g","bp","rp","sep"]].to_string())
