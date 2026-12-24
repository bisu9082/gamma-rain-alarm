"""Hypotheses H1, H2a and H2b, and resampling of station groups within 300 km -> out/further.csv"""
import json,pickle
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import fcluster,linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr
S={k:z for k,z in pickle.load(open('work/stations.pkl','rb')).items() if 'excluded' not in z}; rate=lambda z,sn,k,c,f:z['miss'][sn,'learned',k,c,f].sum()/z['n']
G=json.load(open('raw/isd/stations.json')); F={}
for m in json.load(open('raw/fi/stations.json')): F[m['name']]=F[str(m['rad'])]=m
def place(a): m=G[a[1]] if a[0]=='US' else F[a[1]]; return m['lat'],m['lon']
T=[]
for w in('US','FI'):
    K=[k for k in S if k[0]==w and S[k]['group']=='first_test']; d=100*np.array([rate(S[k],'rain','rpd1997','c1',.75)-rate(S[k],'rain','peak','c1',.75) for k in K]); b=d[np.random.default_rng(1).integers(0,len(d),(5000,len(d)))].mean(1)
    T.append(('H1 scaled minus unscaled correction, 1 h, 0.75',w,len(d),d.mean(),*np.quantile(b,[.025,.975]),np.nan))
    e=[rate(S[k],'rain','peak','c6',.75)-rate(S[k],'rain','uniform','c6',.75) for k in K]; r=spearmanr([S[k]['R2'] for k in K],e); T.append(('rank correlation of R2 and effect of the correction, 6 h, 0.75',w,len(K),r[0],np.nan,np.nan,r[1]))
    K=[k for k in S if k[0]==w]; P=np.radians([place(k) for k in K]); la,lo=P.T; D=2*6371*np.arcsin(np.sqrt(np.clip(np.sin((la[:,None]-la)/2)**2+np.cos(la)[:,None]*np.cos(la)*np.sin((lo[:,None]-lo)/2)**2,0,1))); np.fill_diagonal(D,0); L=fcluster(linkage(squareform(D,checks=False),'complete'),300,'distance'); U=np.unique(L)
    for sn in('rain','dry'):
        for c,f in(('c1',1.),('c1',.75),('c24',.75)):
            v=np.array([rate(S[k],sn,'separate',c,f)-rate(S[k],sn,'uniform',c,f) for k in K]); s=np.array([v[L==u].sum() for u in U]); n=np.array([(L==u).sum() for u in U]); I=np.random.default_rng(1).integers(0,len(U),(5000,len(U))); q=100*s[I].sum(1)/n[I].sum(1); T.append((f'{len(U)} groups within 300 km: rain-specific minus uniform, {sn} start, {c[1:]} h, {f:g}',w,len(K),100*v.mean(),*np.quantile(q,[.025,.975]),np.nan))
T=pd.DataFrame(T,columns='test country stations value lo hi p'.split()).round(3); T.to_csv('out/further.csv',index=False); print(T.to_string())
