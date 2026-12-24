"""Late-time ZTF difference cutouts: the deepest images of each season after the transient. Photometry with the same PSF fit as zph.py."""
import csv,sys,re
L=[l for l in csv.DictReader(open('raw/ztfmeta.csv')) if float(l['obsjd'])>2459020 and float(l['seeing'])<2.6 and l['infobits']=='0' and l['filtercode'] in('zg','zr')]
K=[]
for y in range(2020,2027):
    for f in('zg','zr'):
        q=[l for l in L if l['filtercode']==f and int((float(l['obsjd'])-2451545)/365.25+2000-.4)==y];q.sort(key=lambda l:-float(l['maglimit']));K+=q[:16]
print(len(K),{y:sum(int((float(l['obsjd'])-2451545)/365.25+2000-.4)==y for l in K) for y in range(2020,2027)})
s=open('scripts/zget.py').read();a=s.index('L=[l for');b=s.index('print(len(L))');s=s[:a]+'L=K\n'+s[b:];exec(s)
