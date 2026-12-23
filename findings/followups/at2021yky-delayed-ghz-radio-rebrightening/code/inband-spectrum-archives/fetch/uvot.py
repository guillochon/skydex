import requests,re
from concurrent.futures import ThreadPoolExecutor as X
O={'00097473001':'2024_06','00097473002':'2024_06','00097734001':'2024_08','00097734002':'2024_08','00097734003':'2024_08','00097734004':'2024_12','00014868001':'2021_10','00014868004':'2021_11','00014868012':'2021_12','00014868015':'2022_01'}
def f(a):
    o,ym=a;u=f'https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/{ym}/{o}/uvot/image/';x=requests.get(u,timeout=40);L=re.findall(r'>(sw\w+_sk\.img\.gz)<',x.text);out=[]
    for l in L:
        b=requests.get(u+l,timeout=90).content;open('uvot/'+l,'wb').write(b);out.append((l[13:],len(b)//1000))
    return o,out
with X(3) as p:
    for r in p.map(f,O.items()):print(r,flush=True)
