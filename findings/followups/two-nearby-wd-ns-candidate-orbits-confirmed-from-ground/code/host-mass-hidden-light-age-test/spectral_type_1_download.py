"""Mean DR4 XP spectra of SDSS-classified white dwarfs near 7200 K (Gentile Fusillo et al. 2021)."""
import requests,pandas as pd,io,os,random
from concurrent.futures import ThreadPoolExecutor
r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'J/MNRAS/508/3877/sdssspec','-out.max':3000,'-out':'GaiaEDR3,Gmag,BPmag,RPmag,Plx,TeffH,loggH,MassH,TeffHe,MassHe,specClass,umag,gmag','TeffH':'6600..7700','Gmag':'15..18.6','Pwd':'>0.95'},timeout=80)
L=[l for l in r.text.split('\n') if l and l[0]!='#'];h=L[0].split('\t');d=pd.DataFrame([[x.strip() for x in l.split('\t')] for l in L[3:]],columns=h)
print(len(d),d.specClass.value_counts().to_dict());d=d.drop_duplicates('GaiaEDR3')
random.seed(1);pk=[]
for c,m in(('DA',45),('DC',40),('DQ',40),('DZ',12),('DAH',5),('DQpec',5)):
    s=d[d.specClass==c];pk.append(s.sample(min(m,len(s)),random_state=1))
k=pd.concat(pk);k.to_csv('ctl.csv',index=False);os.makedirs('ctl',exist_ok=True);print(k.specClass.value_counts().to_dict())
def g(s):
    f=f'ctl/{s}.csv'
    if os.path.exists(f):return 1
    for i in range(3):
        try:
            r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='MEAN_SPECTRUM_XP',ID='Gaia DR4 '+s,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='csv'),timeout=60)
            if r.text.startswith('source_id'):open(f,'w').write(r.text);return 1
        except Exception:pass
    return 0
with ThreadPoolExecutor(5) as p:print('got',sum(p.map(g,k.GaiaEDR3)))
