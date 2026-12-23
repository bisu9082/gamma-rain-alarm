"""Alarms that rain alone would have raised during a synthetic release (release size 0), and missed releases without those starts -> out/rain_alone.csv"""
import importlib,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}; SZ=(0.,.5,.75,1.,1.25); C={f'c{h}':[1.]*h for h in(1,3,6,12,24)}; O={}
for (w,n),z in S.items():
    if w=='US': x,P,_=A.us(n); O[w,n]=A.station(x,P,z['cut'],C,SZ,('learned',))
for n,x,P in A.finland():
    if ('FI',n) in S: O['FI',n]=A.station(x,P,'2023-01-01',C,SZ,('learned',))
bad=sum((O[k]['miss'][q]!=S[k]['miss'][q]).any() for k in S for q in O[k]['miss'] if q[4]>0); print('main analysis reproduced, differing entries:',bad); assert bad==0
T=[]
for k,z in O.items():
    for (sn,tn,r,c,f),m in z['miss'].items():
        if f==0: continue
        m0=z['miss'][sn,tn,r,c,0.].sum(); N=z['weeks'][sn].sum(); T.append((*k,sn,r,c,f,100*m.sum()/N,100*(1-m0/N),100*m.sum()/m0 if m0 else np.nan))
D=pd.DataFrame(T,columns='country station start rule release size missed_pct alarm_without_release_pct missed_pct_without_those_starts'.split())
G=D.groupby(['country','start','rule','release','size']).mean(numeric_only=True).round(3); G.to_csv('out/rain_alone.csv'); print(G.xs(('rain','c1',1.),level=('start','release','size')).to_string())
