from g import tap
from concurrent.futures import ThreadPoolExecutor
j=" join gaiadr3.tmass_psc_xsc_best_neighbour x on x.source_id=g.source_id join gaiadr1.tmass_original_valid t on t.designation=x.original_ext_source_id "
c="select top 4000 g.source_id,g.l,g.b,g.parallax,g.parallax_error,g.pm,g.phot_g_mean_mag as gm,g.phot_bp_mean_mag as bp,g.phot_rp_mean_mag as rp,t.j_m,t.j_msigcom,t.h_m,t.h_msigcom,t.ks_m,t.ks_msigcom,t.ph_qual from gaiadr3.gaia_source g"+j+"where t.ph_qual='AAA' and g.ruwe<1.3 and g.bp_rp between 0.5 and 2.6 and abs(g.b)>%s and "
Q={'halo':c%35+"g.parallax_over_error>15 and g.pm>40 and 4.74*g.pm/g.parallax>350 and g.phot_g_mean_mag<16.8",
'disc':c%50+"g.parallax>8 and g.parallax_over_error>50 and g.phot_g_mean_mag between 10 and 15 and g.random_index between 0 and 300000000",
'wd':c%0+"g.parallax>12 and g.parallax_over_error>50 and g.phot_g_mean_mag+5*log10(g.parallax/100)>10+2.6*g.bp_rp and g.phot_g_mean_mag<17"}
def r(k):
    try: tap(Q[k],'t_%s.csv'%k)
    except Exception as e: print(k,str(e)[:200])
with ThreadPoolExecutor(3) as p:list(p.map(r,Q))
