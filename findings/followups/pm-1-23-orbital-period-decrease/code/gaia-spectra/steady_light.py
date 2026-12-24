"""Refit the earlier joint model with a fixed steady share of light. Writes steady_light.csv."""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','velocities-and-joint-model'))
import fit; import csv; from multiprocessing import Pool
def go(a):
    n,s=a; fit.LO[10],fit.HI[10]=max(s-.001,0),s+.001; fit.FREE[n]=fit.FREE[n]+[10]; st=list(fit.ST['spec',n]); st[10]=s; return n,s,round(float(fit.run((n,0,dict(fit.BASE,starts=[st])))[2]),1)
if __name__=='__main__':
    with Pool(3) as P: R=P.map(go,[(n,s) for s in(0,.05,.1) for n in('contactw','doublew')],chunksize=1)
    csv.writer(open(os.path.join(H,'steady_light.csv'),'w',newline='')).writerows([('model','steady_light_over_star','chi2')]+R); print(R)
