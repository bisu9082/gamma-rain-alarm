"""The combined rule with other shares of the false alarms in wet hours -> out/combined_shares.csv
Estimates only: every period had been seen when this was run. Run after 16_combined_rule.py (uses its downloads)."""
import importlib,numpy as np,pandas as pd
M=importlib.import_module('16_combined_rule'); A=M.A; S=M.S
SH=(.1,.25,.5,.75); M.RULES=(('uniform','raw','uniform',None),)+tuple((f'{int(100*s)}','corr','separate',s) for s in SH)+(('time','corr','separate',None),)
O={('FI','2026'):{},('FI','2023-2025'):{},('US','2023-2025'):{}}
for n,x,P in M.finland():
    if ('FI',n) in S: O['FI','2023-2025'][n]=M.evaluate(('FI',n),x,P,'2023-01-01','2026-01-01'); O['FI','2026'][n]=M.evaluate(('FI',n),x,P,'2026-01-01','2027-01-01')
for (w,n),z in S.items():
    if w=='US': x,P,_=A.us(n); O['US','2023-2025'][n]=M.evaluate((w,n),x,P,z['cut'],'2026-01-01')
T=[]
for (w,p),Q in O.items():
    Q={k:z for k,z in Q.items() if 'excluded' not in z}; Y=sum(z['years'] for z in Q.values())
    for r in [q[0] for q in M.RULES]:
        for sn in('rain','dry'):
            for c in('c1','c3','c6','c12','c24'):
                for f in M.SIZES: T.append((w,p,len(Q),r,sn,c,f,100*np.mean([z['miss'][sn,r,c,f].sum()/z['n'][sn] for z in Q.values()]),*(M.interval(Q,sn,r,'uniform',c,f)[:5] if r!='uniform' else (0,)*5),sum(z['fa'][r] for z in Q.values())/Y))
D=pd.DataFrame(T,columns='country period stations wet_share start release size missed_pct diff lo hi stations_worse stations_better false_alarms_per_year'.split()); D.round(3).to_csv('out/combined_shares.csv',index=False)
C=pd.read_csv('out/combined_rule.csv',dtype={'period':str}); C=C[C.rule=='combined'].set_index(['country','period','start','release','size']).missed_pct; h=D[D.wet_share=='50'].set_index(['country','period','start','release','size']).missed_pct.round(3)
print('share of one half against out/combined_rule.csv, largest difference:',float((h-C.reindex(h.index)).abs().max())); assert (h-C.reindex(h.index)).abs().max()<1e-9
