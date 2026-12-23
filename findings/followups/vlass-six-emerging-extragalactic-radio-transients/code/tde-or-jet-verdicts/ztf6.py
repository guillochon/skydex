import pandas as pd,numpy as np
for n in('J0738','J2202','J1346','J0847','J1526'):
    d=pd.read_csv(f'ztf/{n}.csv');d=d[d.catflags==0];print('==',n,len(d))
    for (F,o),g in d.groupby(['filtercode','oid']):
        if len(g)<40:continue
        md=g.mag.median();g=g.assign(b=((g.mjd-58200)//60).astype(int));r=[]
        for b,q in g.groupby('b'):
            if len(q)>=3:r.append((round((q.mjd.mean()-51544.5)/365.25+2000,2),round(md-q.mag.median(),3),round(1.2533*max(1.4826*np.median(abs(q.mag-q.mag.median())),.01)/np.sqrt(len(q)),3)))
        a=np.array([x[1] for x in r]);print(F,o,len(g),'med %.3f sd bins %.3f'%(md,1.4826*np.median(abs(a-np.median(a)))),*(r if n=='J0738' else sorted(r,key=lambda x:-x[1])[:3]))
