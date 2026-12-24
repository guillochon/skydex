import re,csv,numpy as np
R=[]
for f in('xpctl.txt',):
    for l in open(f):
        m=re.match(r"(Gaia\w+) (.+?) ([\d.]+) ([\d.]+) \| ep (\d+) improve (-?\d+) zfit ([\d.]+) dchi2\(true\) ([\d.]+) \(\.172\) (-?\d+) \[\((\S+), '(\S+)'\)",l)
        if m:R.append(m.groups())
        elif l.startswith('Gaia'):print('unparsed',l)
w=csv.writer(open('gaia_controls.csv','w',newline=''));w.writerow('name,bts_type,z_true,alert_mag,epochs,improvement,z_fit,dchi2_at_true_z,dchi2_at_0.172,best_chi2,best_class'.split(','));w.writerows(R)
z=np.array([float(r[2]) for r in R]);f=np.array([float(r[6]) for r in R]);im=np.array([float(r[5]) for r in R]);d=np.array([float(r[8]) for r in R]);D=f-z
print(len(R),'zrange',z.min(),z.max())
for n,m in(('all',im>-99),('30-60',(im>=30)&(im<=60)),('>=30',im>=30),('<30',im<30),('II',np.array([r[1].startswith('SN II') or 'SLSN-II' in r[1] for r in R]))):
    print(n,m.sum(),'within .012',(abs(D[m])<=.0121).sum(),'within .02',(abs(D[m])<=.02).sum(),'med',np.median(D[m]).round(4),'1.48MAD',(1.48*np.median(abs(D[m]))).round(4),'dchi2(.172)>=30',(d[m]>=30).sum(),'max |D|',abs(D[m]).max())
for r in R:
    if abs(float(r[6])-float(r[2]))>.0121 or z[R.index(r)]>.05:print(r)
import collections;print(collections.Counter((r[1],r[10]) for r in R))
