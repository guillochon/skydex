import s3fs,asdf,roman_datamodels,numpy as np,pandas as pd,pickle,os,psutil,sys
from concurrent.futures import ProcessPoolExecutor
R,D=150.32305,2.4491
def l2(n):
    out=f'rom/{n}.pkl'
    if os.path.exists(out): return n,'cached'
    fs=s3fs.S3FileSystem(anon=True); w=asdf.open(fs.open(f'stpubdata/roman/public/1049/L2/{n}_wcs.asdf'))['roman']['wcs_l2']
    x,y=[float(v) for v in w.invert(R,D,with_bounding_box=False)]
    b=asdf.open(fs.open(f'stpubdata/roman/public/1049/L2/{n}_cal.asdf',block_size=16*2**20,cache_type='readahead'),lazy_load=True,memmap=False)['roman'];m=b['meta']
    h=300;X,Y=int(round(x)),int(round(y));x0,y0=max(X-h,0),max(Y-h,0);sl=(slice(y0,Y+h+1),slice(x0,X+h+1))
    o=dict(name=n,x=x,y=y,x0=x0,y0=y0,start=m['exposure']['start_time'].isot,exp=m['exposure']['effective_exposure_time'],conv=float(m['photometry']['conversion_megajanskys']),area=float(m['photometry']['pixel_area']))
    o['data']=np.array(b['data'][sl]);o['dq']=np.array(b['dq'][sl])
    yy,xx=np.mgrid[y0:y0+o['data'].shape[0],x0:x0+o['data'].shape[1]];o['ra'],o['dec']=w(xx.astype(float),yy.astype(float),with_bounding_box=False)
    pickle.dump(o,open(out,'wb'));return n,x,y,o['start'],o['conv'],o['area']
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    N=sorted(set(pd.read_csv('findings/code/roman-j100117p022656-double-transient/double_AB_exposures.csv').name),key=lambda s:(s[-4:]!='f062',s))
    with ProcessPoolExecutor(3) as ex:
        for q in [ex.submit(l2,n) for n in N]:
            try:print(q.result(),flush=True)
            except Exception as e:print('FAIL',repr(e)[:300],flush=True)
