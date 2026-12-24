import re,json,numpy as np
def lay(f,ra0,de0):
    t=open(f,encoding='utf8').read();v=lambda k:[x.strip().strip("'") for x in re.findall(r'<b>%s</b></th>\s*<td>([^<]*)</td>'%k,t)]
    r=np.array(v('CENRA1'),float);d=np.array(v('CENDEC1'),float);return (r-ra0)*np.cos(np.radians(d)),d-de0,v('CCDNUM')
A=lay('dec/hdr.html',129.483,-48.344);B=lay('dec/hdr16.html',131.061,-46.981)
print(len(A[0]),len(B[0]),A[2][:5],B[2][:5],[A[2][i]+'/'+B[2][i] for i in range(min(len(A[2]),len(B[2]))) if A[2][i]!=B[2][i]][:5])
d=json.load(open('na.json'));o=[]
for x in sorted(d,key=lambda x:x['dateobs_center']):
    if x['proc_type']!='instcal' or x['prod_type']!='image' or 'decaps2' in x['archive_filename']:continue
    X=(129.96091-x['ra_center'])*np.cos(np.radians(47.97));Y=-47.974965-x['dec_center']
    L=B if x['dateobs_center']<'2017' else A
    dx=X-L[0];dy=Y-L[1];ok=np.where((abs(dx)<.148)&(abs(dy)<.0735))[0]
    print(x['dateobs_center'][:10],x['ifilter'][0],x['md5sum'],[int(i)+1 for i in ok],[L[2][i] for i in ok],[(round(float(dx[i]),3),round(float(dy[i]),3)) for i in ok])
    if len(ok):o.append((x['dateobs_center'],x['ifilter'][0],x['md5sum'],int(ok[0])+1))
pr={'r':0,'i':0,'z':0,'g':1,'Y':2};o=[q for q in o];o.sort(key=lambda q:(pr[q[1]],q[0]))
open('dec/list.txt','w',newline='\n').write(''.join(f'{q[2]} {q[3]} {q[1]} {q[0]}\n' for q in o if q[1]!='Y'))
