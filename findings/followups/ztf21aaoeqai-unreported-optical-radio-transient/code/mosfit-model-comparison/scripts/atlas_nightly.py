"""Own nightly ATLAS difference fluxes from the raw forced-photometry tables, compared with the published nightly table."""
import csv,numpy as np
D='../radio-brightening-2026/optical_nightly.csv'
R=[]
for i in range(3):
    for l in open(f'data/atlas_{i}.txt').read().splitlines()[1:]:
        p=l.split(); m,f,df,b,e,chi,ap,ms,sky=float(p[0]),float(p[3]),float(p[4]),p[5],int(p[6]),float(p[7]),float(p[15]),float(p[16]),float(p[17])
        if e==0 and 0<df<150 and chi<3 and b in 'co' and -1<ap<-.1: R.append((m,b,f,df,chi))
print(len(R),'exposures kept')
N={}
for m,b,f,df,chi in R: N.setdefault((int(m),b),[]).append((m,f,df*max(1,chi**.5)))
out=[]
for (d,b),L in sorted(N.items()):
    a=np.array(L); w=a[:,2]**-2.; mu=(a[:,1]*w).sum()/w.sum()
    k=abs(a[:,1]-np.median(a[:,1]))<4*a[:,2]; a,w=a[k],w[k]
    if len(a)==0: continue
    mu=(a[:,1]*w).sum()/w.sum(); chi=(((a[:,1]-mu)**2*w).sum()/max(1,len(a)-1)); out.append(((a[:,0]*w).sum()/w.sum(),b,mu,w.sum()**-.5*max(1,chi**.5),len(a)))
for b in 'co':
    q=np.array([(o[2],o[3]) for o in out if o[1]==b and not 59230<o[0]<59400]); s=np.array([(o[2],o[3]) for o in out if o[1]==b and (59000<o[0]<59262 or 59480<o[0]<59900)])
    p=(q[:,0]-np.median(q[:,0]))/q[:,1]; base=float(np.median(q[:,0])); w=s[:,1]**-2.
    print(b,len(q),'quiet median %.2f'%base,'near-season mean %.2f+-%.2f'%((s[:,0]*w).sum()/w.sum(),w.sum()**-.5),'pull MAD %.2f'%(1.4826*np.median(abs(p))))
    out=[(o[0],b,o[2]-base,o[3],o[4]) if o[1]==b else o for o in out]
csv.writer(open('data/atlas_own.csv','w',newline='')).writerows([['mjd','band','flux','err','n']]+[[round(o[0],4),'a'+o[1],round(o[2],3),round(o[3],3),o[4]] for o in out])
W=[r for r in csv.DictReader(open(D)) if r['survey']=='ATLAS']; W={(int(float(r['mjd'])),r['band']):(float(r['flux_uJy']),float(r['err_uJy'])) for r in W}; O={(int(o[0]),o[1]):o for o in out}
K=[k for k in W if k in O]; x=np.array([(O[k][2]-W[k][0],np.hypot(O[k][3],W[k][1])/2**.5) for k in K]); print('nights Wolk',len(W),'own',len(O),'common',len(K),'median diff %.2f'%np.median(x[:,0]),'pull MAD %.2f'%(1.4826*np.median(abs(x[:,0]/x[:,1]))))
print('flare window:')
for k in sorted(set(W)|set(O)):
    if 59268<k[0]<59345: print(k, 'Wolk',W.get(k),'own',tuple(np.round(O[k][2:],1)) if k in O else None)
