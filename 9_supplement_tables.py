"""Tables S1-S7 of the supplementary material (LaTeX) from out/ -> out/supp_tables.tex"""
import re
import pandas as pd
S=pd.read_csv('out/stations.csv'); M=pd.read_csv('out/missed.csv'); Q=pd.read_csv('out/supplement.csv'); A=pd.read_csv('out/false_alarms.csv'); C=open('out/confirmatory.txt').read()
RN=dict(uniform='Uniform',separate='Rain-specific',suppress='No alarms in rain',peak='Rain-based correction',rpd1997='Correction scaled by uncertainty'); W=dict(US='United States',FI='Finland'); SN=dict(rain='in rain',dry='in dry weather'); TEST=dict(first_test='1',second_test='2')
WHY=dict(rain='rain record below the limits',hours='less than 0.5 years of usable hours in one period',starts='fewer than 100 release starts in rain',split='no split leaves 0.5 years on both sides')
def name(c,n):
    if c=='FI': return n
    s,t=n.split('_',1); return f"{t.replace('_',' ').title()}, {s.upper()}"
n0=lambda v:'%.0f'%v; m=lambda v,d=0:(('%.*f'%(d,v)) if round(v,d)!=0 else '0').replace('-','$-$'); O=[]
def grouped(first,groups,sub):   # two-line header
    k=len(first); n=len(sub); return ' & '*(k-1)+''.join(rf' & \multicolumn{{{n}}}{{c}}{{{g}}}' for g in groups)+r'\\ '+' '.join(rf'\cmidrule(lr){{{k+1+i*n}-{k+n+i*n}}}' for i in range(len(groups)))+' '+' & '.join(first+sub*len(groups))+r'\\'
def table(cap,lab,spec,head,rows,long=False):
    b='\n'.join(' & '.join(map(str,r))+r'\\' if r!='-' else r'\midrule' for r in rows); h=head if isinstance(head,str) else ' & '.join(head)+r'\\'
    if long: O.append(rf"""\begin{{longtable}}{{{spec}}}
\caption{{{cap}}}\label{{{lab}}}\\
\toprule {h} \midrule\endfirsthead
\toprule {h} \midrule\endhead
\bottomrule\endfoot
{b}
\end{{longtable}}""")
    else: O.append(rf"""\begin{{table}}[!htbp]\centering
\caption{{{cap}}}\label{{{lab}}}
\begin{{tabular}}{{{spec}}}
\toprule {h} \midrule
{b}
\bottomrule\end{{tabular}}\end{{table}}""")
u=S[S.excluded.isna()].copy(); u['nm']=[name(c,n) for c,n in zip(u.country,u.station)]; u['o']=u.country.map(dict(US=0,FI=1)); u=u.sort_values(['o','group','nm']); R=[]; last=None
for z in u.itertuples():
    if last and last!=z.country: R.append('-')
    last=z.country; R.append((z.nm,TEST[z.group],z.cut[:4],'%.1f'%z.mdi,'%.2f'%z.R2,'%g'%z.exponent,int(z.lag),'%.2f'%z.years,int(z.n),'%.1f'%(100*z.wet_share)))
table(r'The 80 stations used. Test: first or second test. From: first year of the test period. Limit: detection limit (\nSv). $R^2$, $e$ and lag (min): rain model fitted in the learning period. Years: usable data in the test period. Starts: release starts in rain. Wet: share of wet hours in the test period (\%).','tab:s1','@{}lccrrrrrrr@{}',['Station','Test','From','Limit','$R^2$','$e$','Lag','Years','Starts','Wet'],R,True)
v=S[S.excluded.notna()].copy(); v['nm']=[name(c,n) for c,n in zip(v.country,v.station)]; v['o']=v.country.map(dict(US=0,FI=1)); v=v.sort_values(['o','group','nm'])
table(f'The {len(v)} candidate stations that were excluded, with the first rule that they failed (Section 2.2).','tab:s2','@{}lccl@{}',['Station','Country','Test','Reason'],[(z.nm,z.country,TEST[z.group],WHY[z.excluded]) for z in v.itertuples()],True)
A['v']=A.false_alarms_per_year.map('{:.1f}'.format); p=A.set_index(['rule','country','thresholds']).v
table('False alarms per year in the test period, with thresholds learned from the learning period and with thresholds matched again on the test period.','tab:s3','@{}lrrrr@{}',['Rule','US, learned','US, matched','FI, learned','FI, matched'],[(RN[k],p[k,'US','learned'],p[k,'US','rematched'],p[k,'FI','learned'],p[k,'FI','rematched']) for k in RN])
L=M[(M.thresholds=='learned')].set_index(['country','start','rule','release','size']); R=[]
for w in W:
    for sn in SN:
        for k in RN: R.append((w if k=='uniform' and sn=='rain' else '',SN[sn] if k=='uniform' else '',RN[k],*[n0(L.loc[(w,sn,k,f'c{h}',s)].missed_pct) for s in(.5,.75,1.,1.25) for h in(1,6,24)]))
        if (w,sn)!=('FI','dry'): R.append('-')
table(r'Missed constant releases (\%) that last 1, 6 and 24~h, by size (multiples of the detection limit). All sizes, durations and observed shapes, with intervals, are in Supplementary Data~2.','tab:s4','@{}lllrrrrrrrrrrrr@{}',grouped(['','Start','Rule'],['0.5','0.75','1','1.25'],['1','6','24']),R)
V=[(None,'Main analysis'),('4 per year','4 false alarms per year'),('24 per year','24 false alarms per year'),('0.2 mm in 1 h','Wet: 0.2 mm in 1 h'),('0.2 mm in 3 h','Wet: 0.2 mm in 3 h'),('1 mm in 6 h','Wet: 1 mm in 6 h'),('seed 1','Other random seed'),('rounded to 1 nSv/h',r'Rounded to 1 \nSv'),('10 min data','10 min data')]; R=[]
def get(v,w,sn,k):
    if v is None: return n0(L.loc[(w,sn,k,'c1',1.)].missed_pct)
    q=Q[(Q.run==v)&(Q.country==w)&(Q.start==sn)&(Q.rule==k)&(Q.release=='c1')&(Q['size']==1)]; return n0(q.missed_pct.iloc[0]) if len(q) else '--'
for x,l in V: R.append((l,*[get(x,w,sn,k) for w in W for sn in SN for k in('uniform','separate','peak')]))
table(r'Sensitivity: missed 1~h releases at the detection limit (\%). U, uniform; S, rain-specific; C, rain-based correction. The detection limit was computed anew for every variant. Dashes: variant applied to Finland only.','tab:s5','@{}lrrrrrrrrrrrr@{}',grouped(['Variant'],['US, rain','US, dry','FI, rain','FI, dry'],['U','S','C']),R)
R=[]
for w in W:
    for sn in SN:
        for k in RN: q=Q[(Q.run=='10 nSv/h')&(Q.country==w)&(Q.start==sn)&(Q.rule==k)].set_index('release').missed_pct; R.append((w if k=='uniform' and sn=='rain' else '',SN[sn] if k=='uniform' else '',RN[k],*[n0(q[f'c{h}']) for h in(1,3,6,12,24)]))
        if (w,sn)!=('FI','dry'): R.append('-')
table(r'Missed constant releases of 10~\nSv\ (\%), by duration.','tab:s6','@{}lllrrrrr@{}',['','Start','Rule','1 h','3 h','6 h','12 h','24 h'],R)
R=[(W[w],t.replace('rise 1 h, half-life 8 h','rise within 1~h, half-life 8~h').replace('triangle 6 h','triangle of 6~h').replace('1 h pulses','pulses of 1~h'),m(float(a),1),f'{m(float(b),1)} to {m(float(c),1)}') for w,t,a,b,c in re.findall(r'^(US|FI) first_test: peak removal minus uniform, (.+?): (\S+) \[(\S+), (\S+)\]$',C,re.M)]
assert len(R)==6
table(r'Criterion C5: missed releases that vary in time, rain-based correction minus uniform rule (percentage points), at 0.75 times the detection limit, start in rain, first test.','tab:s7','@{}lllr@{}',['','Release','Difference','95\\% interval'],R)
open('out/supp_tables.tex','w').write('\n\n'.join(O)+'\n'); print(len(u),len(v),'tables',len(O))
