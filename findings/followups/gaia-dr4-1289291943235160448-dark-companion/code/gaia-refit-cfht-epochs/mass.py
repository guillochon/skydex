"""Companion mass with my own sampler, raw Gaia epochs, and leave-out tests.  mass.py name,name,...  -> mass_<name>.json"""
import sys,json;from combined import *;import sampler as S
t=raw['t'];i=np.arange(len(t));th=raw['th']
def cfht():
    d=pd.read_csv('cfht_target.csv');d['x']-=d.mx;d['y']-=d.my;d['ex']=np.maximum(d.ex_mad,d.ex_rms).clip(3.);d['ey']=np.maximum(d.ey_mad,d.ey_rms).clip(3.);return d.assign(sv='cfht')[['sv','t','x','y','ex','ey']],{'cfht':3.}
def fground():
    """the finding's table averaged by survey season, with its published shared errors"""
    q=pd.read_csv('../../../../code/gaia-dr4-1289291943235160448-dark-companion/ground_positions.csv');o=[]
    for (s,y),r in q[q.survey.isin(['ztf','ps1','sdss','ptf'])].groupby(['survey','season']):
        W=1/r.sig_mas**2;nb=r.band.nunique();v=[(r[c]*W).sum()/W.sum() for c in('t_jyear','x_mas','y_mas')];e=np.sqrt(1.5/W.sum()+(9+9/nb if s=='ztf' else 9+(64 if s=='ps1' and y<=2010 else 0)+r.season_sig_mas.max()**2/nb));o.append((s,*v,e,e))
    return pd.DataFrame(o,columns='sv t x y ex ey'.split()),{'ztf':4.,'ps1':3.5,'sdss':8.,'ptf':10.}
SY=np.column_stack([f(k*th) for k in(2,3,4) for f in(np.sin,np.cos)]+[np.nan_to_num(raw['cf'])]);EW=[.3]*6+[.3]
g=lambda m,p=():joint(raw[m],list(p))
V=dict(gaia=lambda:joint(raw,[]),gaia_cfht=lambda:joint(raw,[cfht()]),ground=lambda:joint(raw,[fground()]),all=lambda:joint(raw,[fground(),cfht()]),all2=lambda:joint(raw,[fground(),cfht()]),scan=lambda:joint(raw,[],SY,EW),odd=lambda:g(i%2==1),even=lambda:g(i%2==0),fov1=lambda:g(raw['zeta']>0),fov2=lambda:g(raw['zeta']<0),noperi=lambda:g((t<2018.0)|(t>2018.45)),nofirstyr=lambda:g(t>2015.8),nolastyr=lambda:g(t<2019.0),err15=lambda:joint(raw,[]))
orb0=(S.LX.copy(),S.LY.copy())
if __name__=='__main__':
    for v in sys.argv[1].split(','):
        D=V[v.split(':')[0]]();S.LX=orb0[0].copy();S.LY=orb0[1].copy();mod=v.split(':')[1] if ':' in v else ''
        if mod=='nomg':S.LY=np.zeros_like(S.LY)                       # Gaia parallax only, no brightness from the spectrum
        if mod=='faint':S.LX=S.LX+.75                                  # the dwarf 0.75 mag fainter (closer, 1.8 kpc)
        if mod=='bright':S.LX=S.LX-.75                                 # an unresolved twin or an evolved star (3.5 kpc)
        if mod in('local','fast'):S.LX=np.linspace(2.,9.,701);S.LY=-.5*((S.LX-dict(local=5.65,fast=5.87)[mod])/dict(local=.15,fast=.25)[mod])**2   # brightness of nearby stars of this colour
        v=v.replace(':','_')
        if v=='err15':D.sig=np.where(D.isg,D.sig*1.5,D.sig)
        s,l,a=S.run(D,seed=dict(all2=77).get(v,11),N=60,burn=12000,n=14000,thin=20);show(v,s,l,a);m=np.exp(s[:,:,3]).ravel();q=lambda x:np.percentile(x,Q).round(3).tolist();F=lsq(D)[0]
        flat=lambda x:(lambda k:np.interp(np.array(Q)/100,np.cumsum(w[k]),x[k]).round(3).tolist())(np.argsort(x));w=np.where(m<30,m,0);w=w/w.sum()
        json.dump(dict(n=int(D.isg.sum()),chi2_single=round(float(F),1),M2_logprior=q(m),M2_flatprior=flat(m),P=flat(np.exp(s[:,:,0]).ravel()),e=flat(s[:,:,1].ravel()),p_lt_2p2_flat=float(w[m<2.2].sum()),p_lt_3_flat=float(w[m<3].sum()),p_lt_2p2_log=float((m<2.2).mean()),p_lt_3_log=float((m<3).mean()),drift=float(rhat(s))),open(f'mass_{v}.json','w'));np.savez(f'post_{v}.npz',s=s[::2],l=l[::2])
