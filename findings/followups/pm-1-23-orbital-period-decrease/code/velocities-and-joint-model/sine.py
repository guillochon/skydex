"""Fixed-phase sine fits to velocities.csv: v = gamma + K sin 2pi(phase - p0). Scatter beyond the errors is added as jitter."""
import csv,os,numpy as np
R=list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'velocities.csv')))); c=lambda k:np.array([float(r[k]) for r in R]); P=c('phase'); y16=np.array(['2016' in r['exposure_start_utc'] for r in R])
def fit(name,v,e,p0,use):
    q,v,e=P[use],v[use],e[use]; s=np.sin(2*np.pi*(q-p0)); j=5.
    for _ in range(40):
        w=1/np.hypot(e,j); M=np.c_[np.ones_like(s),s]; cv=np.linalg.inv((M*w[:,None]**2).T@M); b=cv@(M.T@(w*w*v)); r=v-M@b; j=np.clip(j*(((r*w)@(r*w))/(len(v)-2))**.5,.5,200)
    print(f'{name:36s} N={len(v):2d} gamma {b[0]:6.1f} K {b[1]:6.1f} +- {cv[1,1]**.5:.1f} scatter {np.std(r):.1f} km/s')
o,oe=c('oiii5592_kms'),c('oiii5592_err'); a=P>=0
fit('O III 5592, phase < 0.84',o,oe,.5,P<.84); fit('O III 5592, all',o,oe,.5,a); fit('O III 5592, 2016',o,oe,.5,y16); fit('O III 5592, 2023',o,oe,.5,~y16)
fit('interstellar 5780 (control)',c('dib5780_control_kms'),c('dib5780_err'),.5,a)
fit('He II 5412 broad emission',c('heii5412_emission_kms'),np.full(len(P),10.),0,a); fit('He II 4686 broad emission',c('heii4686_bisector_kms'),np.full(len(P),10.),0,a)
