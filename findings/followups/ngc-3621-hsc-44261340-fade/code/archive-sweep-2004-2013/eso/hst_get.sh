# 2003 pre-fade HST/ACS HAP-SVM drizzled images used as the scene model (downloaded from MAST)
mkdir -p hst_full
for b in f555w f814w f435w; do curl -s -o hst_full/hst_9492_08_acs_wfc_${b}_j8d708_drc.fits "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/hst_9492_08_acs_wfc_${b}_j8d708_drc.fits"; done
