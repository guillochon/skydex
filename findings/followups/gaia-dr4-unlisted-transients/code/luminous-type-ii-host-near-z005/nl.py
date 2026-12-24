import requests,json
r=requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=file&limit=3000",json={"outfields":["md5sum","caldat","ifilter","exposure","proc_type","prod_type","instrument","proposal","release_date","filesize","archive_filename","ra_center","dec_center","dateobs_center"],"search":[["ra_center",308.2,312.6],["dec_center",-62.4,-60.2],["proc_type","instcal","exact"],["prod_type","image","exact"]]},timeout=300)
j=r.json()[1:];json.dump(j,open('nl.json','w'));print(r.status_code,len(j))
for x in sorted(j,key=lambda x:x['caldat']):print(x['caldat'],x['instrument'],x['ifilter'][:8],x['exposure'],x['proposal'],x['release_date'][:10],x['md5sum'],round(x['filesize']/1e6),x['ra_center'],x['dec_center'])
