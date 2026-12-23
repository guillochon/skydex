"""Reduce all.jsonl to the small tables that check.py reads: plates.csv, recovery.csv, controls.csv."""
import csv,json,numpy as np
A=[json.loads(l) for l in open('all.jsonl')]
R=sorted([r for r in A if r['status']=='ok' and r['ctrl_n']>=300],key=lambda r:r['mjd']); name=lambda r:r['file'].split('_',1)[1]
with open('plates.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow('plate mjd_mid B90 threshold target_over_threshold B_equiv second_pass'.split())
    for r in R: w.writerow([name(r),f"{r['mjd']:.4f}",f"{r['m90']:.2f}",f"{r['thr']:.2f}",f"{r['stat']/r['thr']:.3f}",'' if r['B_eq'] is None or r['stat']<=r['thr'] else f"{r['B_eq']:.1f}",int(bool(r.get('rescue')))])
with open('recovery.csv','w',newline='') as f:   # percentage of the 5 real stars nearest each magnitude that pass 1.2x and 4x the threshold
    w=csv.writer(f); g=np.arange(10,17,.5); w.writerow(['plate']+[f'p12_B{b}' for b in g]+[f'p40_B{b}' for b in g])
    for r in R:
        s=np.array(sorted(r['stars'])); q=[[0 if b>s[-1,0]+.3 else int(round(100*np.mean(s[np.argsort(abs(s[:,0]-b))[:5],1]/r['thr']>F))) for b in g] for F in (1.2,4)]; w.writerow([name(r)]+q[0]+q[1])
with open('controls.csv','w',newline='') as f:   # every blank-position value above its plate's threshold
    w=csv.writer(f); w.writerow(['plate_row','position','over_threshold'])
    for i,r in enumerate(R): w.writerows([i,j,round(x/r['thr'],3)] for j,x in r['ctrl'] if x>r['thr'])
