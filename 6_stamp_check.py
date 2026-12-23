"""Is a RadNet stamp the end or the start of its hour? Fit of dose rate to rain in the 60 min before and after the stamp, training period -> out/radnet_stamp.csv"""
import importlib,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); A.LAGS=(0,-60); T=[]
for (w,n),z in R.items():
    if w=='US' and 'excluded' not in z:
        x,P,_=A.us(n); r=A.residual(x); tr=np.asarray((x.index<z['cut'])&A.warm(x.index)); T.append((n,A.fit_peak(r,{0:P[0]},tr)[2],A.fit_peak(r,{0:P[-60]},tr)[2]))
T=pd.DataFrame(T,columns=['station','R2_rain_before_stamp','R2_rain_after_stamp']); T.round(4).to_csv('out/radnet_stamp.csv',index=False); print(T.iloc[:,1:].describe().round(3)); print('before better at',(T.iloc[:,1]>T.iloc[:,2]).sum(),'of',len(T))
