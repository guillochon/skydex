"""Quick check from the tables in this folder (numpy only): companion masses, minimum hiding ages, final odds."""
import json,csv,numpy as np
fit=json.load(open('host_fits.json'));orb=json.load(open('orbit_refit.json'));odds=json.load(open('odds.json'))
def m2(f,m1):
    lo,hi=.1,5.
    for _ in range(60):
        x=(lo+hi)/2;lo,hi=(x,hi) if x**3/(x+m1)**2<f else (lo,x)
    return x
print('mass functions',{k:round(v['v']['f'],3) for k,v in orb.items()})
for k in('A|H|all|0','A|He|all|0','B|H|all|0'):print(k,'host %.3f'%fit[k]['M'][0],'companion if dark %.3f'%m2(.629 if k[0]=='A' else .549,fit[k]['M'][0]))
r=[x for x in csv.DictReader(open('companion_grid.csv')) if x['star_host_masssys']=='BH0.03']
for m in('1.25','1.29','1.31','1.33','1.35','1.369'):
    q=[x for x in r if x['M2']==m and float(x['dchi2_vs_dark'])<4];h=max(q,key=lambda x:float(x['T2_K']));print('WDJ0209+3804 white dwarf of',m,'needs at least',h['age_ONe_Gyr'],'Gyr; light',h['G_light_fraction'])
for k,v in odds.items():print(k,'P(NS) median %.2f (%.2f-%.2f)'%tuple(v[:3]))
