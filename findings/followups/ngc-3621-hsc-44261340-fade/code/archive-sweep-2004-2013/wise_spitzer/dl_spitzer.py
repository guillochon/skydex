"""Download Spitzer products for Part B: MIPS24 pbcd mosaics (both SINGS AORs), IRS-SL raw/BCD for the 2006 AOR, SINGS enhanced listing."""
import requests, os, re
B = "https://irsa.ipac.caltech.edu/data/SPITZER/SHA/archive/proc/"
urls = [B + "MIPS003600/r5560320/ch1/pbcd/SPITZER_M1_5560320_0000_9_E6437975_maic.fits",
        B + "MIPS003600/r5560320/ch1/pbcd/SPITZER_M1_5560320_0000_9_A33225312_munc.fits",
        B + "MIPS003600/r5560320/ch1/pbcd/SPITZER_M1_5560320_0000_9_A33225313_mcov.fits",
        B + "MIPS003600/r5560576/ch1/pbcd/SPITZER_M1_5560576_0000_9_E6438513_maic.fits",
        B + "MIPS003600/r5560576/ch1/pbcd/SPITZER_M1_5560576_0000_9_A33228439_munc.fits",
        B + "MIPS003600/r5560576/ch1/pbcd/SPITZER_M1_5560576_0000_9_A33228440_mcov.fits"]
urls += [B + f"IRSX006100/r9486592/ch0/raw/SPITZER_S0_9486592_00{n}_0000_7_raw.fits" for n in (20, 21, 22, 23)]
for u in urls:
    f = "data/" + u.split("/")[-1]
    if os.path.exists(f): continue
    r = requests.get(u, timeout=300); print(r.status_code, f, len(r.content))
    if r.ok: open(f, "wb").write(r.content)
# directory listings
for d in (B + "IRSX006100/r9486592/ch0/bcd/", B + "IRSX006100/r9486592/ch0/pbcd/", B + "IRSX006100/r9486592/",
          "https://irsa.ipac.caltech.edu/data/SPITZER/SINGS/galaxies/ngc3621/", "https://irsa.ipac.caltech.edu/data/SPITZER/SINGS/galaxies/ngc3621/MIPS/"):
    r = requests.get(d, timeout=120); print(d, r.status_code)
    if r.ok: print(sorted(set(re.findall(r'href="([^"?/][^"]*)"', r.text)))[:80])
