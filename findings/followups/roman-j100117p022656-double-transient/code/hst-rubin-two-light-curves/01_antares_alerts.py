import requests,json
u='https://api.antares.noirlab.edu/v1/loci/ANT2026wgixv2wxsofz'
r=requests.get(u,timeout=40).json(); a=r['data']['attributes']; print({k:(v if len(str(v))<400 else str(v)[:400]) for k,v in a.items()})
d=requests.get(u+'/alerts?page[limit]=1000',timeout=50).json(); json.dump(d,open('antares.json','w'))
al=sorted(d['data'],key=lambda x:x['attributes']['mjd']); print(len(al),d.get('links'))
p=al[-1]['attributes']['properties']; print(json.dumps({k:v for k,v in p.items()},default=str)[:7000])
for x in al:
    p=x['attributes']['properties']; print(round(x['attributes']['mjd'],4),p.get('ant_passband'),p.get('lsst_diaSource_psfFlux'),p.get('lsst_diaSource_psfFluxErr'),p.get('lsst_diaSource_apFlux'),x['id'])
