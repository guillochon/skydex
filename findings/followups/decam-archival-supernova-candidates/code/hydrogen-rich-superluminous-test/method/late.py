"""Where does the residual of 17 Dec 2015 sit, and how often do comparable galaxies give one as large?"""
import sys; sys.path.insert(0,'scripts'); from dia import *
b=sys.argv[1]; day=float(sys.argv[2]); Tb={'Y':'z'}.get(b,b); F=sorted(glob.glob(f'dec2/*_ooi_{b}_*.fits')); mj={f:fits.open(f)[0].header['MJD-OBS'] for f in F}
off=[f for f in F if mj[f]>57650]; sci=[f for f in F if abs(mj[f]-day)<1][0]
R,mr=stack(off,Tb); A,m=load(sci); o,D,(p,dx,dy,r,med)=run(A,m,R,mr,Tb,fmin=dict(g=1.5,r=2.,i=3.,z=4.)[Tb])
print(b,round(m['mjd'],2),'ref frames',mr['n'],{k:round(float(o[k]),3) for k in('flux','err','err_gal','fwhm')})
off_=lambda e,n:phot(D/med,p,C-e/S+dx,C+n/S+dy,r)*med
G=np.arange(-3.5,3.6,.7); M=np.array([[off_(e,n) for e in G] for n in G]); j=np.unravel_index(np.nanargmax(M),M.shape); print('  peak residual at E,N arcsec',round(G[j[1]],1),round(G[j[0]],1),round(M[j],3),'| at galaxy centre',round(off_(-.247,1.834),3),'| at same radius from galaxy centre, other sides',[round(off_(-.247+1.85*np.cos(a),1.834+1.85*np.sin(a)),3) for a in np.radians([-82+60,-82+120,-82+180,-82+240,-82+300])])
# comparable galaxies in the field, at the same offset, for the same pair of images
q=[]
for k in np.where((ty!='PSF')&inn&(T['flux_r'].values>8)&(T['flux_r'].values<80)&(np.hypot(sx-C,sy-C)>30))[0]:
    for a in np.radians([0,60,120,180,240,300]): q.append(phot(D/med,p,sx[k]+dx+1.85/S*np.cos(a),sy[k]+dy+1.85/S*np.sin(a),r)*med)
q=np.array(q); q=q[np.isfinite(q)]; print('  galaxy control: n',len(q),'median',round(np.median(q),3),'mad-sigma',round(1.48*np.median(abs(q-np.median(q))),3),'std',round(q.std(),3),'fraction >= source',round((q>=o['flux']).mean(),3))
np.savez_compressed(f'out/late_{b}_{int(day)}.npz',D=D[C-20:C+21,C-20:C+21],A=A[C-20:C+21,C-20:C+21])
