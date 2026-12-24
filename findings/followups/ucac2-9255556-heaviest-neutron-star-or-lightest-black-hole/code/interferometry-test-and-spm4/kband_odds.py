"""Step 4. Run the finding's population model (darkness_odds.py) with a K magnitude for every star in every simulated companion.
A null to contrast dK removes all companions brighter than that. Nine prior sets; three runs at a time."""
import sys,re,json,subprocess,numpy as np
Z='zen/code/';COM='--grid zen/code/data/kappa_profile_colesa.json --m1 1.02,0.12 --g 11.875 --ag 0.458,0.10 --plx 0.605,0.015 --rvs 0.0:0.0,0.05:0.0,0.10:0.17,0.20:1.0 --n 1500000 '
W='--wdpen 0.01,0.10 ';K=W+'--egap 0.02 --twin 0.15 '
V=dict(nominal=W,calib=K+'--sNS 0.092',calib_lo=K+'--sNS 0.0029',calib_hi=K+'--sNS 1.0',more_triples=W+'--pbin 0.20 --ptrip 0.03 --twin 0.2',no_mass_loss=W+'--mloss 0.0,0.0',turnoff=W+'--tocap 0.96 --ms_bright 0.5',no_wd_penalty='--wdpen 1.0,1.0',wd_uncapped=W+'--wdcap_inner 1.38')
GR={'single NS/BH':('single_NS','single_BH'),'two stars':('MS+MS_pair',),'three stars':('MS_triple',),'white dwarf(s) + star(s)':('WD+MS','WD+2MS','2WD+MS'),'white dwarfs only':('WD+WD','3WD')}
def one(n):
    H=[l for l in open('mam.txt') if l.startswith('#SpT')][0].split();T=[]
    for l in open('mam.txt'):
        if re.match(r'^[FGKM]\d\.?\d*V ',l):
            r=l.split()
            try:T.append((float(r[H.index('Msun')]),float(r[H.index('M_Ks')])))
            except(ValueError,IndexError):pass
    T=np.array(T);lm=np.unique(T[:,0]);MK=np.array([T[T[:,0]==x,1].mean() for x in lm])
    src=open(Z+'darkness_odds.py').read();a='    M2 = mnow.sum(1); Lc = Lg.sum(1)\n';assert a in src;C={}
    src=src.replace(a,a+'    CAP.update(ms=ms,mi=mi,PLX=PLX)\n').replace('    # classes\n','    CAP.update(L=L)\n    # classes\n',1).replace('    out = dict(version=','    CAP.update(cls=cls,w=w)\n    out = dict(version=',1)
    ns={'__name__':'odds','__file__':Z+'darkness_odds.py','CAP':C};exec(compile(src,'odds','exec'),ns);ns['main']((COM+V[n]+f' --out paper_{n}.json').split())
    ms=C['ms'];LK=np.where(ms,10**(-.4*np.interp(np.where(ms,C['mi'],1),lm,MK)),0).sum(1);g=10**(-.4*(9.244-.05+5*np.log10(C['PLX'])-10))
    dK=np.where(LK>0,-2.5*np.log10((LK/(g-LK).clip(1e-9)).clip(1e-12)),99);w=C['w']*C['L'];o=dict(P_null={},classes={});b=np.arange(3,8.01,.1)
    for l in(5,5.5,6,6.8):o['P_null'][str(l)]=float(w[dK>l].sum()/w.sum())
    for c,m in GR.items():
        s=np.isin(C['cls'],m);ww=w[s];i=np.argsort(dK[s]);q=dict(now=float(ww.sum()/w.sum()),after_null={l:float(ww[dK[s]>float(l)].sum()/w[dK>float(l)].sum()) for l in o['P_null']},seen={l:float(ww[dK[s]<=float(l)].sum()/ww.sum()) for l in o['P_null']})
        if ww[dK[s]<90].sum()>0:q['dK']=np.interp([.025,.16,.5,.84,.975],np.cumsum(ww[i])/ww.sum(),dK[s][i]).round(2).tolist()
        if n=='nominal':q['hist']=(np.histogram(dK[s],b,weights=ww)[0]/w.sum()).round(6).tolist()
        o['classes'][c]=q
    json.dump(o,open(f'k_{n}.json','w'))
if __name__=='__main__':
    if len(sys.argv)>1:one(sys.argv[1]);sys.exit()
    v=list(V)
    for i in range(0,len(v),3):
        for p in[subprocess.Popen([sys.executable,__file__,n],stdout=subprocess.DEVNULL) for n in v[i:i+3]]:assert p.wait()==0
    R={n:json.load(open(f'k_{n}.json')) for n in v};json.dump(R,open('kband_odds.json','w'),indent=1)
    for n,o in R.items():print(n,'P(null at 6.8) %.3f'%o['P_null']['6.8'],{c:(round(q['now'],4),round(q['after_null']['6.8'],3),q.get('dK')) for c,q in o['classes'].items()})
