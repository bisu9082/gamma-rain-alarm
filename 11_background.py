"""Thresholds relative to the background of each station (median dose rate, May to October of the learning period) -> out/background.csv"""
import importlib,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}; T=[]
def add(w,n,x):
    z=S[w,n]; b=float(np.nanmedian(x[A.warm(x.index)&(x.index<z['cut'])])); u,(wet,dry)=z['thr']['learned','uniform'][0],z['thr']['learned','separate']; T.append((w,n,b,u,dry,wet,100*u/b,100*dry/b,100*wet/b))
for w,n in S:
    if w=='US': add(w,n,A.us(n)[0])
for n,x,P in A.finland():
    if ('FI',n) in S: add('FI',n,x)
T=pd.DataFrame(T,columns='country station background uniform dry wet uniform_pct dry_pct wet_pct'.split()); T.round(2).to_csv('out/background.csv',index=False); print(T.groupby('country').median(numeric_only=True).round(1).to_string())
