"""When do alarms start in dry weather? Local solar time of alarm onsets in dry hours of the test period -> out/dry_alarm_hours.csv"""
import importlib,json,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); G=json.load(open('raw/isd/stations.json')); LON={('US',k):v['lon'] for k,v in G.items()}; LON.update({('FI',m['name']):m['lon'] for m in json.load(open('raw/fi/stations.json'))}); H={}
def add(w,n,x,P):
    z=R[w,n]; p=P[0]; ix=x.index; te=np.asarray((ix>=z['cut'])&A.warm(ix)); v,r=A.prepare(A.residual(x),p,te); dry=~(A.roll(p,3)>=1-1e-6).values; loc=((ix.hour+LON[w,n]/15)%24).values
    for k,th in(('uniform',z['thr']['learned','uniform'][1]),('separate',z['thr']['learned','separate'][1])):
        i=np.where(v&dry&(r>th))[0]; on=i[np.r_[True,np.diff(i)>A.GAP]] if len(i) else i; h=H.setdefault((w,k),np.zeros(8)); np.add.at(h,(loc[on]//3).astype(int),1)
    H.setdefault((w,'usable dry hours'),np.zeros(8)); np.add.at(H[w,'usable dry hours'],(loc[v&dry]//3).astype(int),1)
for (w,n),z in R.items():
    if w=='US' and 'excluded' not in z: x,P,_=A.us(n); add(w,n,x,P)
for n,x,P in A.finland():
    if 'excluded' not in R['FI',n]: add('FI',n,x,P)
D=pd.DataFrame(H,index=[f'{3*i}-{3*i+3} h' for i in range(8)]).T; D['total']=D.sum(1); D.to_csv('out/dry_alarm_hours.csv'); print(D.astype(int).to_string())
