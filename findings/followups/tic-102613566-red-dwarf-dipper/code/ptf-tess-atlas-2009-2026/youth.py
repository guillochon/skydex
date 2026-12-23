import pandas as pd,numpy as np,json
import astropy.units as u;from astropy.coordinates import SkyCoord
O={}
n=pd.read_csv("y_apnb.txt");S=490716751059021056;q=n[(n.ew_espels_halpha_uncertainty<.35)&(n.source_id!=S)];v=q.ew_espels_halpha;m=v.median();s=1.4826*(v-m).abs().median();x=-0.3367
print("Halpha pEW (nm): star",x,"similar stars n",len(q),"median",round(m,3),"scatter",round(s,3),"rank fraction more negative",round((v<x).mean(),3));O["halpha"]=dict(star=x,err=.127,n=len(q),median=float(m),scatter=float(s),frac_below=float((v<x).mean()))
c=pd.read_csv("y_comov.txt");D=1000/c.parallax;st=c[c.source_id==S].iloc[0]
# predicted proper motion for co-motion with the star at each position, marginalised over RV of the star
r0=SkyCoord(st.ra*u.deg,st.dec*u.deg)
def pred(pr,pd_,rv):
    s=SkyCoord(st.ra*u.deg,st.dec*u.deg,distance=1000/st.parallax*u.pc,pm_ra_cosdec=pr*u.mas/u.yr,pm_dec=pd_*u.mas/u.yr,radial_velocity=rv*u.km/u.s);V=s.velocity.d_xyz.to(u.km/u.s).value
    a,d=np.radians(c.ra.values),np.radians(c.dec.values);e=np.array([-np.sin(a),np.cos(a),0*a]);k=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]);return V@e,V@k
va,vd=4.74047*c.pmra/c.parallax,4.74047*c.pmdec/c.parallax;sep=np.hypot((c.ra-st.ra)*np.cos(np.radians(67.98)),c.dec-st.dec)
P=np.c_[(c.ra-st.ra)*np.cos(np.radians(67.98))*np.pi/180*266,(c.dec-st.dec)*np.pi/180*266];
def count(pr,pd_,ex=True):
    best=0;w=None
    for rv in range(-60,61,10):
        A,B=pred(pr,pd_,rv);k=(np.hypot(va-A,vd-B)<2.)&(c.source_id!=S)
        if k.sum()>best or w is None:best=k.sum();w=(rv,k)
    return best,w
b,w=count(st.pmra,st.pmdec);print("stars",len(c),"within 2 km/s:",b,"best RV",w[0]);print(c[w[1]].assign(sep=sep)[["sep","parallax","pmra","pmdec","g","bp_rp","rv","ruwe"]].sort_values("sep").round(2).head(20).to_string())
# control: rotate the proper-motion vector about the local mean motion (same peculiar speed)
mu=np.array([c.pmra.median(),c.pmdec.median()]);d=np.array([st.pmra,st.pmdec])-mu;C=[]
for a in np.radians(np.arange(20,360,20)):
    R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);C.append(count(*(mu+R@d))[0])
print("local mean pm",mu,"control counts",sorted(C));O["comoving"]=dict(field_stars=len(c),within_2kms=int(b),control_counts=[int(i) for i in sorted(C)],radius_deg=4)
# CMD height over the local sequence
M=c.g+5*np.log10(c.parallax)-10;k=(c.bp_rp-st.bp_rp).abs()<.12;MG=st.g+5*np.log10(st.parallax)-10;print("M_G star",round(MG,2),"local stars same colour n",k.sum(),"median",round(M[k].median(),2),"pct brighter",round((M[k]<MG).mean(),3));O["cmd"]=dict(MG=float(MG),n=int(k.sum()),median=float(M[k].median()),frac_brighter=float((M[k]<MG).mean()))
json.dump(O,open("youth.json","w"),indent=1)
