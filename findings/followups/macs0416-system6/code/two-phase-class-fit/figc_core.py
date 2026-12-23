from phot import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
P=[('Webb F444W, A+B\n2026-01-10',['D_f444w_2026_f444w_2023.fits'],'AB'),('Hubble F140W, A+B\n2025-09-02',['D_f140w_2025-09-02_ifjz11020.fits'],'AB'),
('Hubble, C  2019-08-04\nF105W+F125W+F160W',[f'D_{b}_2019-08-04_{v}.fits' for b,v in(('f105w','idm92a050'),('f125w','idm92a030'),('f160w','idm92a040'))],'C'),
('Hubble, C  2019-09-06\nF105W+F125W+F160W',[f'D_{b}_2019-09-06_{v}.fits' for b,v in(('f105w','idm92e050'),('f125w','idm92e040'),('f160w','idm92e030'))],'C'),
]

c0={'AB':SRC[:2].mean(0),'C':SRC[2]}
def draw(ax):
  for a,(t,fs,w) in zip(ax,P):
    im=np.nanmean([fits.getdata('cut/'+f) for f in fs],0);hd=fits.getheader('cut/'+fs[0]);W=WCS(hd);px=abs(W.wcs.cdelt[0])*3600
    im=nd.gaussian_filter(np.nan_to_num(im),.06/px)
    x,y=W.world_to_pixel_values(*c0[w]);h=4.2/px;s=im[max(0,int(y-h)):int(y+h),max(0,int(x-h)):int(x+h)];v=1.4826*np.median(abs(s-np.median(s)))*6
    if 'f140w' in fs[0]:v140=v
    a.imshow(im,origin='lower',cmap='RdBu_r',vmin=-v,vmax=v,extent=[(-.5-x)*px,(im.shape[1]-.5-x)*px,(-.5-y)*px,(im.shape[0]-.5-y)*px]);a.set_xlim(-4,4);a.set_ylim(-4,4)
    for n,p in zip('ABC',SRC):
        if n in w:
            X,Y=W.world_to_pixel_values(*p);X=(X-x)*px;Y=(Y-y)*px;a.add_patch(plt.Circle((X,Y),.45,fill=False,color='k',lw=1.1));a.text(X+.55,Y+.45,n,fontsize=12,weight='bold')
    a.set_title(t,fontsize=9.5);a.set_xticks([]);a.set_yticks([]);a.plot([-3.6,-2.6],[-3.6,-3.6],'k',lw=2);a.text(-3.1,-3.4,'1″',ha='center',fontsize=9)

