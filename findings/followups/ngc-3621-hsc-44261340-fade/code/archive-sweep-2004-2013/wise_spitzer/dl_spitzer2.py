"""Download SINGS DR5 MIPS24 mosaic + all IRS AOR 9486592 BCD (ch0 SL, ch2 LL) headers' parent files + SINGS IRS listing."""
import requests, os, re
B = "https://irsa.ipac.caltech.edu/data/SPITZER/SHA/archive/proc/IRSX006100/r9486592/"
S = "https://irsa.ipac.caltech.edu/data/SPITZER/SINGS/galaxies/ngc3621/"
def get(u, f):
    if os.path.exists(f): return
    r = requests.get(u, timeout=300); print(r.status_code, f, len(r.content))
    if r.ok: open(f, "wb").write(r.content)
for n in ("ngc3621_mips24_image_v5-0.fits", "ngc3621_mips24_image_v5-0_wt.fits"):
    get(S + "MIPS/" + n, "data/" + n)
os.makedirs("data/irs", exist_ok=True)
for ch in ("ch0", "ch2"):
    r = requests.get(B + ch + "/bcd/", timeout=120)
    fs = sorted(set(x for x in re.findall(r'href="([^"]+_bcd\.fits)"', r.text)))
    print(ch, len(fs))
    for f in fs: get(B + ch + "/bcd/" + f, "data/irs/" + f)
get(B + "SPITZER_S_9486592_DOC.fits", "data/irs/SPITZER_S_9486592_DOC.fits")
get(B + "QualityAnalysis_9486592.README", "data/irs/QualityAnalysis_9486592.README")
for d in ("IRS/",):
    r = requests.get(S + d, timeout=120); print(S + d, r.status_code)
    if r.ok: print(sorted(set(re.findall(r'href="([^"?/][^"]*)"', r.text))))
