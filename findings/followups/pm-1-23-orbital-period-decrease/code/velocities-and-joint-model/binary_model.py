"""Roche binary light-curve + velocity model. Star 1 = O star (absorption lines), star 2 = wind star.
phase 0 = star 2 in front of star 1. Lengths in units of separation a. q=M2/M1."""
import numpy as np, numba as nb
def pot(x,y,z,q,p1):  # Kopal potential, star 1 at origin, star 2 at x=1; corotating
    r1=np.sqrt(x*x+y*y+z*z); r2=np.sqrt((x-1)**2+y*y+z*z); return 1/r1+q*(1/r2-x)+(1+q)/2*(x*x+y*y)
@nb.njit(cache=True)
def _pot(x,y,z,q):
    r1=np.sqrt(x*x+y*y+z*z); r2=np.sqrt((x-1)**2+y*y+z*z); return 1/r1+q*(1/r2-x)+(1+q)/2*(x*x+y*y)
@nb.njit(cache=True)
def lag1(q):
    a,b=.01,.99
    for _ in range(60):
        x=(a+b)/2; d=-1/x**2+q*(1/(1-x)**2-1)+(1+q)*x
        if d<0: a=x
        else: b=x
    return (a+b)/2
@nb.njit(cache=True)
def lag23(q):  # potential of the outer point behind the lighter star (star 2 if q<1): contact limit
    best=0.
    a,b=1.01,2.5
    for _ in range(60):
        x=(a+b)/2; d=-1/x**2-q/(x-1)**2-q+(1+q)*x
        if d<0: a=x
        else: b=x
    u=_pot((a+b)/2,0.,0.,q); a,b=-2.5,-.01
    for _ in range(60):
        x=(a+b)/2; d=1/x**2+q/(1-x)**2-q+(1+q)*x
        if d>0: b=x
        else: a=x
    return max(u,_pot((a+b)/2,0.,0.,q))
@nb.njit(cache=True)
def mesh(q,om,xL,nt):
    """surface of the star at the origin at potential om, cut at x=xL (neck). returns pos, normal, area, g"""
    P=[]
    for i in range(nt):
        th=np.pi*(i+.5)/nt; n=max(4,int(2*nt*np.sin(th)))
        for j in range(n):
            ph=2*np.pi*(j+.5)/n; l=np.cos(th); m=np.sin(th)*np.cos(ph); k=np.sin(th)*np.sin(ph)  # polar axis along x: neck well sampled
            rm=.95 if l<=0 else min(.95,xL/l)
            # outward march to the first crossing
            r=.02; dr=.02; hit=False
            while r<rm:
                r2=min(r+dr,rm)
                if _pot(l*r2,m*r2,k*r2,q)<om: hit=True; break
                r=r2
                if r2==rm: break
            if not hit: continue
            a=r; b=r2
            for _ in range(28):
                c=(a+b)/2
                if _pot(l*c,m*c,k*c,q)<om: b=c
                else: a=c
            r=(a+b)/2; x,y,z=l*r,m*r,k*r; r1=r**3; r2_=((x-1)**2+y*y+z*z)**1.5
            gx=-x/r1-q*((x-1)/r2_+1)+(1+q)*x; gy=-y/r1-q*y/r2_+(1+q)*y; gz=-z/r1-q*z/r2_; g=np.sqrt(gx*gx+gy*gy+gz*gz)
            nx,ny,nz=-gx/g,-gy/g,-gz/g; mu=max(.05,nx*l+ny*m+nz*k); dA=r*r*(np.pi/nt)*np.sin(th)*(2*np.pi/n)/mu
            P.append((x,y,z,nx,ny,nz,dA,g))
    o=np.empty((len(P),8))
    for i in range(len(P)):
        for j in range(8): o[i,j]=P[i][j]
    return o
HCK=1.4388e8  # A K
def planck(T,w): return 1/np.expm1(HCK/w/T)
# wind column: T(b,z) = int_z^inf ds /(r (r-1+eps)), lengths in wind-star radii
_b=np.concatenate([np.linspace(0,3,121),np.linspace(3.1,14,80)]); _z=np.linspace(-14,14,561)
def _tab():
    B,Z=np.meshgrid(_b,_z,indexing='ij'); r=np.sqrt(B*B+Z*Z); f=np.where(r>1,1/(r*np.maximum(r-1+.02,.02)),0.); c=np.zeros_like(f); d=_z[1]-_z[0]
    c[:,:-1]=np.cumsum(((f[:,1:]+f[:,:-1])/2*d)[:,::-1],1)[:,::-1]; return c
TAB=_tab()
@nb.njit(cache=True)
def _lc(S1,I1,S2,I2,ph,inc,q,u1,u2,tau,Rw,TAB,nb_):
    """returns flux of each star and flux-weighted line-of-sight velocity (units of a*omega) of star 1"""
    F1=np.zeros(len(ph));F2=np.zeros(len(ph));V1=np.zeros(len(ph)); si,ci=np.sin(inc),np.cos(inc); xc=q/(1+q)
    for t in range(len(ph)):
        a=2*np.pi*ph[t]; ca,sa=np.cos(a),np.sin(a)
        # direction to observer in corotating frame: phase 0 -> +x side (star 2 in front)
        ox,oy,oz=si*ca,si*sa*-1.,ci
        ex,ey=sa,ca                     # sky axis e1 (in plane, perpendicular to o)
        fx,fy,fz=-ci*ca,ci*sa,si        # sky axis e2
        for w in range(2):
            A=S1 if w==0 else S2; I=I1 if w==0 else I2; B=S2 if w==0 else S1; bx=1. if w==0 else 0.; ax=0. if w==0 else 1.; u=u1 if w==0 else u2
            front=(bx-ax)*ox>0
            sil=np.zeros(nb_)
            if front:   # silhouette of the other star around its projected centre
                for i in range(len(B)):
                    dx=B[i,0]-bx; X=dx*ex+B[i,1]*ey; Y=dx*fx+B[i,1]*fy+B[i,2]*fz; r=np.sqrt(X*X+Y*Y); k=int((np.arctan2(Y,X)/(2*np.pi)+.5)*nb_)%nb_
                    if r>sil[k]: sil[k]=r
                m=sil.copy()
                for k in range(nb_): sil[k]=max(m[k],(m[k-1]+m[(k+1)%nb_])/2)
            for i in range(len(A)):
                mu=A[i,3]*ox+A[i,4]*oy+A[i,5]*oz
                if mu<=0: continue
                dx=A[i,0]-bx; X=dx*ex+A[i,1]*ey; Y=dx*fx+A[i,1]*fy+A[i,2]*fz; r=np.sqrt(X*X+Y*Y)
                if front:
                    k=(np.arctan2(Y,X)/(2*np.pi)+.5)*nb_-.5; k0=int(np.floor(k)); f=k-k0
                    if r<sil[k0%nb_]*(1-f)+sil[(k0+1)%nb_]*f: continue
                s=I[i]*mu*A[i,6]*(1-u*(1-mu))
                if w==0 and tau>0:
                    z=(dx*ox+A[i,1]*oy+A[i,2]*oz)/Rw; b=r/Rw
                    ib=b*40. if b<3 else 121+(b-3.1)/(10.9/79) ; ib=min(max(ib,0.),199.); iz=min(max((z+14)*20.,0.),559.); i0=int(ib);j0=int(iz); fb=ib-i0; fz_=iz-j0
                    c=(TAB[i0,j0]*(1-fz_)+TAB[i0,j0+1]*fz_)*(1-fb)+(TAB[i0+1,j0]*(1-fz_)+TAB[i0+1,j0+1]*fz_)*fb
                    s*=np.exp(-tau*c)
                if w==0:
                    F1[t]+=s; V1[t]+=s*(-( -(A[i,1])*ox+(A[i,0]-xc)*oy))   # v = omega x r ; + = receding
                else: F2[t]+=s
    return F1,F2,V1/np.maximum(F1,1e-30)
def sphere(R,nt):
    P=[]
    for i in range(nt):
        th=np.pi*(i+.5)/nt; n=max(4,int(2*nt*np.sin(th))); p=2*np.pi*(np.arange(n)+.5)/n; N=np.c_[np.full(n,np.cos(th)),np.sin(th)*np.cos(p),np.sin(th)*np.sin(p)]; P.append(np.c_[N*R,N,np.full(n,R*R*np.pi/nt*np.sin(th)*2*np.pi/n),np.ones(n)])
    return np.concatenate(P)
def omfill(q,f):
    """f: 0..1 = linear size (radius toward the pole-side) fraction of the lobe; 1..2 = contact, 1 + fillout"""
    xL=lag1(q); oL=_pot(xL,0.,0.,q)
    if f>=1: return oL+(f-1)*(lag23(q)-oL),xL
    r=np.linspace(.02,.7,1400); y=np.array([_pot(0.,0.,x,q) for x in r]); rp=np.interp(-oL,-y,r); return _pot(0.,0.,f*rp,q),xL
def binary(ph,q,inc,f1,f2,T1,T2,waves=(4770.,5510.,6230.),tau=0.,u1=.25,u2=.25,alb=1.,beta=.25,nt=36,contact=None,sph=None):
    """contact: common fillout 0..1 -> overrides f1,f2"""
    if contact is not None: f1=1+contact; 
    o1,xL=omfill(q,f1); S1=mesh(q,o1,xL,nt)
    if contact is not None:
        o2=o1/q+(1-1/q)/2*1.0 if False else None
        # same physical surface: transform potential: om' = om/q + (q-1)/(2q) in the frame of star 2
        o2=o1/q+(q-1)/(2*q); xL2=1-xL
    else: o2,xL2=omfill(1/q,f2)
    S2=mesh(1/q,o2,xL2,nt) if sph is None else sphere(sph,nt); S2=S2.copy(); S2[:,0]=1-S2[:,0]; S2[:,3]*=-1; S2[:,1]*=-1; S2[:,4]*=-1
    R=[]
    T4=[]
    for S,T in((S1,T1),(S2,T2)):
        g=S[:,7]; w=S[:,6]; t=g**(4*beta); t*=T**4*w.sum()/(t*w).sum(); T4.append(t)
    L=[(T4[0]*S1[:,6]).sum(),(T4[1]*S2[:,6]).sum()]
    out=[]
    for S,x0,l,t in((S1,1.,L[1],T4[0]),(S2,0.,L[0],T4[1])):
        d=np.c_[x0-S[:,0],-S[:,1],-S[:,2]]; r=np.sqrt((d**2).sum(1)); cg=np.clip((d*S[:,3:6]).sum(1)/r,0,None); out.append((t+alb*l*cg/(4*np.pi*r*r)*1.)**.25)
    Rw=(S2[:,6].sum()/(4*np.pi))**.5; F=[]
    for w in waves:
        a,b,v=_lc(S1,planck(out[0],w)*1.,S2,planck(out[1],w)*1.,np.asarray(ph,float),inc,q,u1,u2,tau,Rw,TAB,72); F.append((a,b)); 
        if w==waves[min(1,len(waves)-1)]: V=v
    return F,V,(S1[:,6].sum()/(4*np.pi))**.5,Rw
