"""Fit host + white-dwarf companion light, parallax and photocentre orbit together. Companions of 1.29 Msun and up use general-relativistic radii and cooling (Althaus+2022, ONe cores); colours from the Montreal 1.30 Msun H grid. Also scans a floor on host-mass systematics."""
import numpy as np,json,sys
from white_dwarf_fit import *
from cooling_tracks import mt,HC,CL,CM,CT
import cooling_tracks as lp
Rsun=695700.
h,t130=mt(1.30)
R130=np.sqrt(6.674e-8*1.30*1.989e33/10**9.301)/1e5  # km, radius of the grid models near zero temperature
def comp(m2,T2,cols):
    i=lambda c:np.interp(T2,t130[:,0],t130[:,HC.index(c)])
    g=i('g');R=np.sqrt(6.674e-8*1.30*1.989e33/10**g)/1e5;d=-5*np.log10(lp.RGR[m2]/R)
    return np.array([i(c)+d for c in cols]),-.4*(i('Mbol')+d-4.74)
def comp_low(m2,T2,cols):   # Montreal CO-core tables and radii for M<=1.25; ONe ages from Camisassa+2019
    h,t=mt(m2);i=lambda c:np.interp(T2,t[:,0],t[:,HC.index(c)]);lL=-.4*(i('Mbol')-4.74)
    a=[np.interp(-lL,-CL,CT[k]) for k in range(4)];return np.array([i(c) for c in cols]),lL,float(np.interp(m2,CM,a)),float(np.interp(T2,t[:,0],t[:,-1])/1e9)
def run(n,atm,sysM=0.0,drop=('W1',)):
    bands=[k for k in OBS[n] if k not in drop];b,m,e=setup(n,bands,0);pl,pe=PLX[n];f0,ef=F[n]
    lt=np.linspace(np.log10(5500 if n=='A' else 11000),np.log10(9000 if n=='A' else 19000),71);lg=np.linspace(7.5,8.8,131);T,G=np.meshgrid(lt,lg,indexing='ij')
    H=ATM[atm].arr(10**T,G,b);M1=ATM[atm].arr(10**T,G,['M'])[...,0];HG=ATM[atm].arr(10**T,G,['G'])[...,0]
    mu=5*np.log10(100/pl);emu=5/np.log(10)*pe/pl;C=np.diag(e**2)+emu**2;I=np.linalg.inv(C)
    r=m-mu-H;x0=np.einsum('...i,ij,...j',r,I,r).min();out=[]
    off=np.arange(-.09,.0901,.015) if sysM else [0.]     # host-mass systematic, marginalised by profile
    for M2 in [1.15,1.20,1.25,1.29,1.31,1.33,1.35,1.369]:
        for T2 in np.r_[3000:8000:250,8000:24001:500]:
            if M2<1.29:cm,lL,a1,a2=comp_low(M2,T2,b+['G'])
            else:(cm,lL),a2=comp(M2,T2,b+['G']),np.nan;a1=lp.age(M2,lL)
            tot=-2.5*np.log10(10**(-.4*H)+10**(-.4*cm[:-1]));eps=1/(1+10**(-.4*(HG-cm[-1])))
            r=m-mu-tot;x=np.einsum('...i,ij,...j',r,I,r);bx=1e9
            for o in off:
                Mh=M1+o;Mt=Mh+M2;u=M2/Mt-eps;y=x+((np.sign(u)*abs(u)**3*Mt-f0)/ef)**2+(0 if not sysM else (o/sysM)**2);k=y.argmin()
                if y.flat[k]<bx:bx=y.flat[k];ke=eps.flat[k];km=Mh.flat[k]
            out.append((M2,T2,bx-x0,ke,km,lL,a1,a2))
    return np.array(out),x0
if __name__=='__main__':
    res={}
    for n,a in(('B','H'),('A','H'),('A','He')):
        for sM in(0,.03):
            o,x0=run(n,a,sM);res[f'{n}{a}{sM}']=o.tolist();print(f'== {n} {a} host-mass systematic {sM}: dark chi2 {x0:.1f}')
            for M2 in np.unique(o[:,0]):
                q=o[o[:,0]==M2];k=q[:,2].argmin();ok=q[q[:,2]<4];h=ok[ok[:,1].argmax()] if len(ok) else None
                print('  M2 %.3f best dchi2 %.1f T2 %.0f eps %.4f M1 %.3f'%(M2,q[k,2],q[k,1],q[k,3],q[k,4]),'| hottest T2 %.0f eps %.4f logL %.2f age ONe %.2f CO %.2f Gyr'%(h[1],h[3],h[5],h[6],h[7]) if h is not None else '| excluded')
    json.dump(res,open('companion_grid.json','w'))
