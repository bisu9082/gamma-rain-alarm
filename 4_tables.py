"""All numbers used in the paper -> out/*.csv. Intervals resample stations, and weeks within stations."""
import json,os,pickle
import numpy as np,pandas as pd
R=pickle.load(open('work/stations.pkl','rb')); os.makedirs('out',exist_ok=True); S={k:z for k,z in R.items() if 'excluded' not in z}; Z=json.load(open('work/shapes.json'))
first=next(iter(S.values())); RULES=('uniform','separate','suppress','peak','rpd1997'); KEYS=list(first['miss'])
def interval(w,sn,tn,k,c,f,B=5000):
    K=[z for a,z in S.items() if a[0]==w]; D=[z['miss'][sn,tn,k,c,f]-z['miss'][sn,tn,'uniform',c,f] for z in K]; d=np.array([v.sum()/z['n'] for v,z in zip(D,K)]); rng=np.random.default_rng(1); I=rng.integers(0,len(K),(B,len(K))); A=100*d[I].mean(1); W=[]
    for v,z in zip(D,K): N=z['weeks'][sn]; u=np.where(N>0)[0]; m=rng.multinomial(len(u),np.ones(len(u))/len(u),size=1000); W.append((m@v[u])/(m@N[u]))
    C=100*np.array(W)[I,rng.integers(0,1000,I.shape)].mean(1); lo,hi=min(np.quantile(A,.025),np.quantile(C,.025)),max(np.quantile(A,.975),np.quantile(C,.975)); return 100*d.mean(),lo,hi,int((d>0).sum()),int((d<0).sum())
T=[]
for sn,tn,k,c,f in KEYS:
    for w in('US','FI'):
        m=100*np.mean([z['miss'][sn,tn,k,c,f].sum()/z['n'] for a,z in S.items() if a[0]==w]); T.append((w,sn,tn,k,c,f,m)+((0,)*5 if k=='uniform' else interval(w,sn,tn,k,c,f)))
T=pd.DataFrame(T,columns='country start thresholds rule release size missed_pct diff lo hi stations_worse stations_better'.split()); T.round(3).to_csv('out/missed.csv',index=False)
F=[(w,tn,k,sum(z['false_alarms'][tn,k] for a,z in S.items() if a[0]==w)/sum(z['years'] for a,z in S.items() if a[0]==w)) for w in('US','FI') for tn in('learned','rematched') for k in RULES]; pd.DataFrame(F,columns=['country','thresholds','rule','false_alarms_per_year']).round(3).to_csv('out/false_alarms.csv',index=False)
pd.DataFrame([dict(country=a[0],station=a[1],**{k:z.get(k) for k in('group','excluded','cut','exponent','slope','R2','lag','mdi','years','n','wet_share')}) for a,z in R.items()]).to_csv('out/stations.csv',index=False)
q=T.set_index(['country','start','thresholds','rule','release','size']); g=lambda w,k,c,f=.75:q.loc[(w,'rain','learned',k,c,f)]; short=[c for c in Z if Z[c]['h_half']<=3]; long=[c for c in Z if Z[c]['h_half']>5]
print('R1',{w:sum(g(w,'separate',c).lo>0 for c in short) for w in('US','FI')},'need 4 of',len(short),'| R2',{w:sum(g(w,'separate',c).hi<0 for c in long) for w in('US','FI')},'of',len(long),'| R3 FI',sum(g('FI','peak',c).hi<0 for c in Z),'of',len(Z)); print('rows',len(T))
