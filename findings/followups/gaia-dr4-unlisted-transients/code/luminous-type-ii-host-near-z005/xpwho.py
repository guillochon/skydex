import numpy as np,sys;sys.path.insert(0,'s')
src=open('s/xpjoint.py').read().split("t1=time.time()")[0];exec(src)
for z in(.048,.054):
  for ph in(1,0):
    per={}
    for G in gs:
        D=stack([o for o in O if round(o[0])==G]);day=G-2160.8;sc=max(1,(min(lin(*D,bbf(t),2)[0] for t in(5000,8000,15000))/(len(D[0])-7)))
        for t in TT:
            h=t[5];k=np.where(np.isfinite(h))[0]
            if gr[k[-1]]<760 or gr[k[0]]>430 or (ph and not(day*.93-12<=t[3]<=(day+38)*.97+12)):continue
            h2=h.copy();h2[:k[0]]=np.nanmedian(h[k[0]:k[0]+20]);h2[k[-1]+1:]=np.nanmedian(h[k[-1]-20:k[-1]]);x,c,_=lin(*D,np.interp(cen/(1+z),gr,h2),2);per.setdefault(t[0],{}).setdefault(int(day+.5),[]).append((x/sc,round(t[3])))
    n=len(gs);L=[(sum(min(v)[0] for v in p.values()),s,C[s],{d:min(v)[1] for d,v in p.items()}) for s,p in per.items() if len(p)==n]
    print('z',z,'phase' if ph else 'free');[print('   ',round(a,1),b,c,d) for a,b,c,d in sorted(L)[:10]]
