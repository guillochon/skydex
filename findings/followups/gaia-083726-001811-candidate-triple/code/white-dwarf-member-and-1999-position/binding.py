import numpy as np
rng=np.random.default_rng(5);N=200000
import csv
R={r['source_id'][-6:]:r for r in csv.DictReader(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../../../code/gaia-083726-001811-candidate-triple/stars.csv')))};f=lambda s,k:float(R[s][k])
A,B,C='354432','830848','078016'
plx=np.average([f(s,'parallax') for s in(A,B,C)],weights=[f(s,'parallax_error')**-2 for s in(A,B,C)])+.06;d=1000/plx;print('d',d)
def pm(s,extra=0):return np.array([rng.normal(f(s,k),np.hypot(f(s,k+'_error'),extra),N) for k in('pmra','pmdec')])
k=4.74047/plx
sepAB=.784*d;sepO=26.7*d
def P(v,s,M):return np.mean(v<np.sqrt(2*887.13*M/s))
for ex in [0,.1]:
    a,b,c=pm(A,ex),pm(B,ex),pm(C,ex)
    vi=k*np.hypot(*(a-b));mA,mB=.2,.6;cm=(mA*a+mB*b)/(mA+mB);vo=k*np.hypot(*(c-cm));vA=k*np.hypot(*(c-a))
    print('extra',ex,'inner v pct',np.percentile(vi,[5,50,95]).round(2),'vesc',round(np.sqrt(2*887.13*.8/sepAB),2),'frac below',P(vi,sepAB,.8))
    for mc in [.55,1.0]:print('  outer v (AB cm) pct',np.percentile(vo,[5,50,95]).round(2),'vesc',round(np.sqrt(2*887.13*(.8+mc)/sepO),2),'frac below',round(P(vo,sepO,.8+mc),3))
print('RV A-C',32.59-30.12,'+-',np.hypot(5.15,1))
