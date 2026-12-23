"""Both search passes over every cutout, merged into all.jsonl (one line per plate). About 2-3 h on 4 cores."""
import os,sys,glob,json,traceback
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
import search,rescue_search
def one(a):
    f,second=a
    try: return dict(rescue_search._run(f,True),rescue=True) if second else search.run(f)
    except Exception: return dict(file=os.path.basename(f)[:-5],status='error',err=traceback.format_exc()[-300:],**(dict(rescue=True) if second else {}))
if __name__=='__main__':
    with Pool(4) as p:
        A={r['file']:r for r in p.imap_unordered(one,[(f,False) for f in glob.glob('sess/cutouts/*.fits')],chunksize=2)}
        redo=[(f'sess/cutouts/{n}.fits',True) for n,r in A.items() if r['status']=='unregistered']
        for r in p.imap_unordered(one,redo,chunksize=2): A[r['file']]=r
    with open('all.jsonl','w') as o:
        for r in sorted(A.values(),key=lambda r:r.get('mjd') or 0): o.write(json.dumps(r,default=float)+'\n')
