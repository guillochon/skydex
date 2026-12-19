"""Run scene_fit.fit_frame over every prepared frame (FORS2 in-window, WFI in-window, WFI 2000 and FORS1/FORS2 1999-2001 pre-fade validation)."""
import json, glob
import scene_fit as sf
sets = {"scene_fit_results.jsonl": sorted(glob.glob("prep/FORS2.2009*.fits") + glob.glob("prep/FORS2.2010*.fits")),
        "scene_fit_wfi.jsonl": [l.strip() for l in open("list_wfi_on.txt")],
        "scene_fit_wfi2000.jsonl": [l.strip() for l in open("list_wfi2000_on.txt")],
        "scene_fit_prefade.jsonl": sorted(glob.glob("prep/FORS.1999*.fits") + glob.glob("prep/FORS2.2001*.fits"))}
for out, files in sets.items():
    for f in files:
        try: o = sf.fit_frame(f)
        except Exception as ex: print("FAIL", f, ex); continue
        print("   local sigma %.3f (global %.3f), local-control median %.3f uJy" % (o["sigma_local_uJy"], o["sigma_global_uJy"], o["local_ctrl_median_uJy"]), flush=True)
        open(out, "a").write(json.dumps(o) + "\n")
