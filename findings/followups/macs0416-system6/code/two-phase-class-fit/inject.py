"""Recover sources of 60 nJy added to the 2019 visits at C and at control positions, using a star PSF from the same difference grid."""
from run_hst import *
from photutils.aperture import CircularAperture as CA, aperture_photometry as ap
def star(b):  # empirical PSF: brightest isolated point source in the 2014 stack (JWST catalogue not needed)
    R=np.load(f'cut/ref_{b}.npy');return R
def run(b,f):
    fr=Frame(f,px,20);R=np.load(f'cut/ref_{b}.npy')
    # model PSF: Moffat matched to WFC3/IR drz FWHM; EE normalised to infinity with table value at 0.26"
    fw={'f105w':.21,'f125w':.215,'f160w':.23,'f140w':.222}[b]
    rng=np.random.default_rng(3);x0,y0=fr.w.world_to_pixel_values(*SRC[2]);D,Rf,s,sc=diff(fr,None,.09,refimg=R)
    yy,xx=fr.yy,fr.xx
    def psf(x,y,be=2.2):
        a=fw/px/2/np.sqrt(2**(1/be)-1);r2=(xx-x)**2+(yy-y)**2
        return (be-1)/np.pi/a**2*(1+r2/a**2)**-be
    out=[]
    for rad,ee in((.26,EE26[b]),(.15,EE26[b]*.8)):
        base=measure(D,Rf,fr,rad,.6,.9,ee,0,b)[2][2]
        got=measure(D+60*psf(x0,y0),Rf,fr,rad,.6,.9,ee,0,b)[2][2]
        out.append((b,f.split('_')[2],rad,round(base,1),round(got-base,1)))
    return out
if __name__=='__main__':
    for b in('f125w','f160w'):
        for f in F:
            if f'h_{b}_2019' in f and ('idm92a' in f or 'idm92e' in f):print(*run(b,f))
