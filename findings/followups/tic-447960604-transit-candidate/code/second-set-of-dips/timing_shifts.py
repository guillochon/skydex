"""Size of the timing shifts two giant planets would cause, for each candidate period of the second object.

Planar three-body integration, 3000 days, 0.834 Msun star, 0.5 and 0.4 Jupiter masses. Prints half the peak-to-peak
deviation from the best straight line, in minutes. A scale check only: masses and eccentricities are unknown."""
import numpy as np
from scipy.integrate import solve_ivp
G=2.9591220828e-4; Ms=.834; MJ=9.5458e-4; PA=109.035
def run(PB,mA,mB,eA=0,eB=0,wA=0,wB=0,tA=1522.861,tB=1566.269):
    m=np.array([Ms,mA*MJ,mB*MJ]); X=[];V=[]
    for P,mm,e,w,tt in((PA,m[1],eA,wA,tA),(PB,m[2],eB,wB,tB)):
        a=(G*(Ms+mm)*(P/2/np.pi)**2)**(1/3); f=-w+np.pi/2 # transit at true longitude pi/2
        E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f/2)); M=E-e*np.sin(E)+2*np.pi*(1500-tt)/P
        for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E)) if _ else M
        r=a*np.array([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)]); n=2*np.pi/P; d=n/(1-e*np.cos(E)); v=a*np.array([-np.sin(E)*d,np.sqrt(1-e*e)*np.cos(E)*d]); R=np.array([[np.cos(w),-np.sin(w)],[np.sin(w),np.cos(w)]]); X.append(R@r);V.append(R@v)
    x0=np.vstack([[0,0],*X]); v0=np.vstack([[0,0],*V]); 
    def f(t,y):
        x=y[:6].reshape(3,2); a=np.zeros((3,2))
        for i in range(3):
            for j in range(3):
                if i!=j: d=x[j]-x[i]; a[i]+=G*m[j]*d/(d@d)**1.5
        return np.r_[y[6:],a.ravel()]
    ev=[]
    for i in(1,2):
        g=lambda t,y,i=i:y[2*i]-y[0]; g.direction=-1; ev.append(g)
    s=solve_ivp(f,(1500,4500),np.r_[x0.ravel(),v0.ravel()],method='DOP853',rtol=1e-9,atol=1e-11,events=ev); return s.t_events
def oc(t): n=np.round((t-t[0])/np.median(np.diff(t))); r=t-np.polyval(np.polyfit(n,t,1),n); return np.ptp(r)/2*1440
for PB in(311.488,155.744,103.829,77.872,62.298,51.915):
    out=[]
    for eA,eB,w in((0,0,0),(.05,.05,2.),(.1,.1,4.)):
        try: a,b=run(PB,.5,.4,eA,eB,0,w); out.append('e=%.2f A %.0f B %.0f min'%(eA,oc(a),oc(b)))
        except Exception as x: out.append('fail/unstable')
    print('P_B=%.2f ratio %.4f:'%(PB,max(PB,PA)/min(PB,PA)),out,flush=True)
