import re,json,numpy as np
from matplotlib.path import Path
P=json.load(open('pos.json'))
def inside(s,ra,de):
    if not isinstance(s,str) and s is np.ma.masked:return False
    s=str(s);ok=False
    for q in re.split('POLYGON',s)[1:]:
        n=[float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?',q)]
        ok|=Path(np.array(n[:len(n)//2*2]).reshape(-1,2)).contains_point((ra,de))
    m=re.match(r'CIRCLE.*?([\d.]+) +([-\d.]+) +([\d.]+)',s)
    if m:
        a=[float(x) for x in m.groups()];ok|=np.hypot((ra-a[0])*np.cos(np.radians(de)),de-a[1])<a[2]
    return ok
