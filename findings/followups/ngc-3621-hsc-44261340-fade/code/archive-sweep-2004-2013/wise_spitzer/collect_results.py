"""Merge the per-step JSON outputs into results_wise_spitzer.json."""
import json
J = lambda f: json.load(open(f))
w = J("wise_diff_results.json"); m = J("mips24_results.json"); irs = J("irs_slit_check.json")["summary"]
cats = J("wise_catalogs.json"); ep = J("wise_epochs.json"); sw = J("spitzer_warm_check.json"); sw2 = J("spitzer_warm_check2.json")
dl = open("dl_wise.log").read().splitlines()[-1]
out = {
 "target": dict(name="HSC 44261340", galaxy="NGC 3621", ra=169.553735, dec=-32.828286, mu=29.11, d_Mpc=6.64),
 "A1_wise_epochs_covering_star": ep,
 "A1_download": dict(note="L1b 600\" cutouts from IRSA IBE; some frames return persistent HTTP 500", summary=dl),
 "A2_wise_difference": {k: v for k, v in w.items() if k != "method"}, "A2_method": w["method"],
 "A3_catalogues_within_10arcsec": dict(allwise=cats["allwise_p3as_psd"], catwise2020=cats["catwise_2020"],
     untimely_neo7_tile_1691m334_16_epochs_per_band=cats["untimely_neo7_1691m334"],
     nearest_allwise_arcsec=22.6, nearest_untimely_arcsec="~29-31 (W1/W2, e000-e002)"),
 "B_spitzer_warm_mission": dict(sia2_rows_in_2009_05_15_to_2013_12_31_at_position=sw["sia2_rows_in_warm_window_2009-05-15_2013-12-31"],
     sia2_rows_total=sw["sia2_rows_total"], sia2_dates=sw["sia2_dates"], within_72arcsec_warm_rows=len(sw2["warm_window_within_72arcsec"]),
     sha_dataservice="retired (HTTP 404); SIA2 spitzer_sha enumerates every SHA AOR product"),
 "B_mips24": {k: v for k, v in m.items() if k != "method"}, "B_mips24_method": m["method"],
 "B_irs": irs,
}
json.dump(out, open("results_wise_spitzer.json", "w"), indent=1, default=str)
print("written")
