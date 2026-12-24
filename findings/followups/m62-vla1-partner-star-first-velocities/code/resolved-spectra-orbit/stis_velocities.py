import numpy as np,re,pickle
from concurrent.futures import ProcessPoolExecutor as PE
import absv
from absv import *
def one(y0):
    E,off=prep(y0); ex=np.median(off); vg=np.arange(-600,601,20.); out=[]
    for t in('05500-3.50','06000-3.50'):
        v=[];e=[]
        for i in range(len(V)):
            X,v0,r,_,_=chi_curve(E[i],t,4.6,vg,ex); k0=int(np.clip(np.argmin(X),2,len(vg)-3)); p=np.polyfit(vg[k0-2:k0+3],X[k0-2:k0+3],2); v.append(v0); e.append(1/np.sqrt(max(p[0],1e-6)))
        out.append((v,e))
    return y0,np.array(out)
def muse():
    r=[]
    for l in open('zenodo/p.txt',errors='replace'):
        m=re.match(r'^(\d{5}\.\d{3})\s+20\S+\s+\S+\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)',l)
        if m and not l.rstrip().endswith((' q',' c')): r.append([float(m[1]),float(m[3].replace('\u2212','-')),float(m[4]),float(m[2])])
    a=np.array(r); return a[np.abs(a[:,0]-58254.304)>.01]
def ls(t,v,e,f):
    out=[];W=1/e**2
    for q in f:
        ph=2*np.pi*q*t; A=np.column_stack([np.cos(ph),np.sin(ph),np.ones_like(t)]); c=np.linalg.solve((A.T*W)@A,(A.T*W)@v); out.append([np.sum(W*(v-A@c)**2),np.hypot(c[0],c[1]),c[2]])
    return np.array(out)
if __name__=='__main__':
    with PE(3) as ex: R=dict(ex.map(one,[891,727,816,769,944,536]))
    o=np.argsort(T); t=T[o]
    for k in R: print(k,'v',np.round(R[k].mean(0)[0][o]).astype(int),'e',np.round(R[k].mean(0)[1][o]).astype(int))
    c=[727,816,769,944]; M=np.array([R[k].mean(0)[0]-R[k].mean(0)[0].mean() for k in c]);Er=np.array([np.hypot(R[k].mean(0)[1],12) for k in c]); W=1/Er**2; cm=(M*W).sum(0)/W.sum(0); ce=1/np.sqrt(W.sum(0))
    print('common',np.round(cm[o]),np.round(ce[o])); v=(R[891].mean(0)[0]-cm)[o]; e=np.sqrt(R[891].mean(0)[1]**2+ce**2+15**2)[o]
    print('target',np.round(v),np.round(e),'chi2 const %.0f'%np.sum(((v-np.average(v,weights=1/e**2))/e)**2))
    np.savetxt('hst/stis_abs.txt',np.c_[t,v,e],fmt='%.5f %.1f %.1f')
    m=muse(); print(len(m)); np.savetxt('muse/pub.txt',m,fmt='%.3f %.1f %.1f %.0f')
    f=np.arange(1/50.,1/.15,1/(50*20.)); L=ls(t,v,e,f); i=np.argsort(L[:,0])[:400]; seen=[]
    for j in i:
        if all(abs(f[j]-g)>.015 for g in seen): seen.append(f[j]); print('P=%.4f chi2 %.1f K %.0f g %.0f'%(1/f[j],*L[j]))
        if len(seen)>14: break
