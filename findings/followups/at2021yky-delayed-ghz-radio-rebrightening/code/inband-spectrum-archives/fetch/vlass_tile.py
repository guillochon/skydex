import requests
from concurrent.futures import ThreadPoolExecutor as X
B='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync'
import glob,re
def f(t):
    i=f'nrao:VLASS/VLASS3.2.se.T17t02.J010941+273000.06.2048.v1.I.iter3.image.pbcor.{t}.subim.fits'
    q=requests.get(B,params={'ID':i,'CIRCLE':'17.42 27.5 0.75'},timeout=500);open(f'raw/vb/{t}.fits','wb').write(q.content);return t,q.status_code,len(q.content)
with X(2) as p:print(*p.map(f,['tt0','tt1']))
