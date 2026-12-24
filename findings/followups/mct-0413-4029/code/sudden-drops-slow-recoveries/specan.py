"""PG 1526+014: Balmer lines, continuum slope and other lines in five spectra (2000 faint, 2001, 2008, 2011, 2021 bright)."""
import pickle,numpy as np
O=pickle.load(open("spec/all.pkl","rb"));c=299792.458
L=dict(Ha=6564.6,Hb=4862.7,Hg=4341.7,Hd=4102.9,He=3971.2)
def norm(w,f,v,l,in_,out,span=None):
    k=(w>l-out)&(w<l+out);cc=k&(abs(w-l)>in_)&(v>0);p=np.polyfit(w[cc]-l,f[cc],1,w=np.sqrt(v[cc]));m=np.polyval(p,w-l);return f/m,v*m*m
print("equivalent widths, A (vac), full line and core +-8A central depth")
for d in sorted(O):
    w,f,v=O[d];o=[]
    for n,l in L.items():
        r=(110,170) if n in("Ha","Hb") else (75,110) if n=="Hg" else (55,75) if n=="Hd" else (35,45)
        y,iv=norm(w,f,v,l,*r);k=(abs(w-l)<r[0])&(iv>0);dw=np.gradient(w);ew=((1-y)*dw)[k].sum();e=np.sqrt((dw[k]**2/iv[k]).sum());q=(abs(w-l)<6)&(iv>0);dep=1-np.average(y[q],weights=iv[q]);ed=iv[q].sum()**-.5;o.append(f"{n} {ew:.2f}±{e:.2f} core {dep:.3f}±{ed:.3f}")
    print(d,"; ".join(o))
S=dict(HeII4686=4687.0,CaK=3934.8,MgII4481=4482.6,HeI4471=4472.7,HeI5876=5877.2,CIV5805=5803,SiII6347=6348.9,OI7774=7774)
for d in sorted(O):
    w,f,v=O[d];o=[]
    for n,l in S.items():
        y,iv=norm(w,f,v,l,8,60);k=(abs(w-l)<5)&(iv>0);dw=np.gradient(w);o.append(f"{n} {((1-y)*dw)[k].sum()*1000:.0f}±{1000*np.sqrt((dw[k]**2/iv[k]).sum()):.0f}")
    print(d,"mA:"," ".join(o))
print("continuum ratios to 2011 after scaling at 5500, and synthetic flux level")
B=[4000,4200,4550,5200,5500,6000,6900,7400,8000,8700];r=O["2011-03-28"]
lev=lambda s,b:np.median(s[1][abs(s[0]-b)<25])
for d in sorted(O): x=np.array([lev(O[d],b)/lev(r,b) for b in B]);print(d,"f5500",round(lev(O[d],5500),2),(x/x[4]).round(3))
