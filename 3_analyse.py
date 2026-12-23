"""Alarm rules at equal training-period false alarms, tested with releases added to real records -> work/stations.pkl
Rules: uniform threshold; separate wet and dry thresholds; no alarms in rain; rain peak subtracted; rain peak subtracted and scaled by its uncertainty (1997 style)."""
import glob,json,os,pickle,re,sys,time,zipfile
import numpy as np,pandas as pd
from numpy.lib.stride_tricks import sliding_window_view as win
RULES=('uniform','separate','suppress','peak','rpd1997'); SIZES=(.25,.5,.75,1.,1.25,1.5,2.); LAGS=(0,15,30,45,60); EXPO=(.2,.3,.4,.5,.6,.8,1.)
GRID=np.arange(-5,200.01,.25); BIG=1e6; YEAR=8766; GAP=6; N=1   # N: samples per hour
OPT=dict(target=12,wet_hours=3,wet_mm=1.,seed=0,decay=True,exponents=EXPO,rain_shift_h=0,wet_share=None)   # the main analysis; 5_supplement.py and 10_alarm_share.py change one entry at a time
H=pd.date_range('2019-01-01','2025-12-31 23:00',freq='h'); T0=H[0]
SHAPES={**{f'c{h}':[1.]*h for h in(1,3,6,12,24)},**{c:z['shape'] for c,z in json.load(open('work/shapes.json')).items()}}
warm=lambda ix:ix.month.isin(range(5,11)); roll=lambda p,h:p.rolling(h*N,min_periods=h*N).sum()
# ---------- records
def radnet(n):
    z=zipfile.ZipFile(f'raw/radnet/{n}.zip'); Q=[]
    for f in z.namelist():
        if re.search(r'_(2019|202[0-5])\.csv$',f):
            d=pd.read_csv(z.open(f),low_memory=False); d.columns=[c.strip() for c in d.columns]; k=[c for c in d.columns if c.startswith('DOSE')]
            if k: Q.append(pd.DataFrame(dict(t=pd.to_datetime(d['SAMPLE COLLECTION TIME'],format='%m/%d/%Y %H:%M:%S',errors='coerce'),x=pd.to_numeric(d[k[0]],errors='coerce'))))
    q=pd.concat(Q).dropna().sort_values('t'); h=q.t.dt.floor('h'); return pd.DataFrame(dict(x=q.x,m=(q.t-h).dt.total_seconds()/60)).groupby(h).mean().reindex(H)
def gauge(n):
    P=[]
    for f in sorted(glob.glob(f'raw/isd/{n}_*.csv.gz')):
        w=pd.read_csv(f,dtype=str)
        if not len(w) or 'AA1' not in w or w.AA1.notna().sum()==0: continue
        a=w.AA1.fillna(',').str.split(',',expand=True); P.append(pd.DataFrame(dict(t=pd.to_datetime(w.DATE),v=(pd.to_numeric(a[1],errors='coerce')/10).where((a[0]=='01')&(a[1]!='9999')))))
    return pd.concat(P) if P else None
def us(n,seed=0):
    """dose rate with integer rounding undone by dithering, and rain summed over the 60 min before each (drifting) RadNet stamp, for every lag"""
    P=gauge(n)
    if P is None: return None
    h=P.groupby(P.t.dt.floor('h')).v.max(); s=h[h.index.month.isin(range(5,11))]; info=(round(float(s.sum()/max(s.notna().sum()/4416,1e-9))),int(s.notna().sum())); mm=int(P.t.dt.minute.mode()[0]); g=radnet(n)
    h=h.reindex(pd.date_range('2018-12-31','2026-01-01 23:00',freq='h')); e=(h.index-T0).total_seconds().values/60+mm; T=(H-T0).total_seconds().values/60+g.m.interpolate().bfill().ffill().values; E=np.r_[e[0]-60,e]
    def rain(lag):
        f=lambda v:(lambda C:np.interp(T-lag,E,C)-np.interp(T-lag-60,E,C))(np.r_[0,np.cumsum(v)]); return pd.Series(np.where(f(h.isna().astype(float).values)>1e-6,np.nan,f(h.fillna(0).values)),index=H)
    return g.x+np.random.default_rng(seed).uniform(-.5,.5,len(g)),{L:rain(L) for L in LAGS},info
def finland(ten_min=False):
    def cat(k):
        A=[]
        for f in sorted(glob.glob(f'raw/fi/{k}_*.npz')): z=np.load(f); A.append(pd.DataFrame(dict(v=z['V'],lat=z['P'][:,0].round(4),lon=z['P'][:,1].round(4),t=pd.to_datetime(z['P'][:,2].astype('int64'),unit='s'))))
        return dict(list(pd.concat(A).groupby(['lat','lon'])))
    R,W=cat('rad'),cat('wx'); ix=pd.date_range('2019-01-01','2025-12-31 23:50',freq='10min')
    for m in json.load(open('raw/fi/stations.json')):
        d=lambda k:111.2*np.hypot(m['lat']-k[0],(m['lon']-k[1])*np.cos(np.radians(m['lat'])))
        def pick(G):   # stations that moved: join all positions within 5 km, nearest first
            s=None
            for k in sorted([k for k in G if d(k)<=5],key=d): q=G[k].groupby('t').v.mean(); s=q if s is None else s.combine_first(q)
            return pd.Series(np.nan,index=ix) if s is None else s.reindex(ix)
        x=pick(R)*1000; p=pick(W)/6
        if ten_min: yield m['name'],x,{10*k:p.shift(k) for k in range(7)}
        else: yield m['name'],x.resample('h').mean().where(x.resample('h').count()>=4),{10*k:p.shift(k).resample('h').sum(min_count=6) for k in range(7)}
# ---------- rules
def residual(x): return x-x.shift(1).rolling(168*N,min_periods=120*N).median()
L1,L2=np.log(2)/26.8,np.log(2)/19.9; _t=np.arange(360.); KERN=(np.exp(-L1*_t)+L1/(L2-L1)*(np.exp(-L1*_t)-np.exp(-L2*_t))+np.exp(-L2*_t))
def response(p,e):
    q=np.power(p.fillna(0).values*N,e); return pd.Series(np.convolve(q,KERN.reshape(-1,60//N).mean(1))[:len(q)] if OPT['decay'] else q,index=p.index)
def fit_peak(r,P,train):
    best=None
    for L,p in P.items():
        ok=train&r.notna()&p.notna()&(roll(p,6)>0)
        for e in OPT['exponents']:
            f=response(p,e)[ok]; y=r[ok]; a=float((f*y).sum()/(f**2).sum()); R2=1-float(((y-a*f)**2).sum()/((y-y.mean())**2).sum())
            if best is None or R2>best[2]: best=(e,a,R2,L)
    return best
def episodes(z,mask): 
    i=np.where(mask)[0]; v=z[i]; return np.array([(lambda h:0 if not len(h) else 1+int((np.diff(h)>GAP*N).sum()))(i[v>c]) for c in GRID])
def lowest(n,t): b=np.where(n>t+1e-9)[0]; return min(b[-1]+1,len(GRID)-1) if len(b) else 0
def count(z,mask,th): a=np.where(mask&(z>th))[0]; return 1+int((np.diff(a)>GAP*N).sum()) if len(a) else 0
def prepare(r,p,period):   # usable hours and lightly dithered residual
    v=period&r.notna().values&roll(p,6).notna().values; return v,np.where(v,r.values+np.random.default_rng(OPT['seed']).uniform(-.5,.5,len(r))/(6 if N==1 else 1),-BIG)
def thresholds(z,v,wet,target):
    w,d=episodes(z,v&wet),episodes(z,v&~wet); kd=lowest(d,target*(1-((v&wet).sum()/v.sum() if OPT['wet_share'] is None else OPT['wet_share']))); return dict(uniform=(GRID[lowest(w+d,target)],)*2,separate=(GRID[lowest(w,target-d[kd])],GRID[kd]),suppress=(BIG*10,GRID[lowest(d,target)]))
def detection_limit(z,v,dry,u): ok=win(v,6*N).all(1); return float(np.quantile(u-win(z,6*N).max(1)[ok&dry[:len(ok)]],.9))
def station(x,P,cut,shapes=None,sizes=SIZES,thresholds_used=('learned','rematched')):
    shapes=shapes or SHAPES
    p=P[0]; ix=x.index; tr=np.asarray((ix<cut)&warm(ix)); te=np.asarray((ix>=cut)&warm(ix)); r=residual(x); full=roll(p,6).notna().values; hrs=[float((s&r.notna().values&full).sum()/N/YEAR) for s in(tr,te)]
    if min(hrs)<.5: return dict(excluded='hours')
    wr=roll(p,OPT['wet_hours']); wet=(wr>=OPT['wet_mm']-1e-6).values; dry=(roll(p,12)==0).values; known=wr.notna().values; Q={k:q.shift(OPT['rain_shift_h']*N) for k,q in P.items()} if OPT['rain_shift_h'] else P
    e,a,R2,L=fit_peak(r,Q,tr); pk=a*response(Q[L],e); rk=residual(x-pk).where(r.notna()); v,z=prepare(r,p,tr); vk,zk=prepare(rk,p,tr); s0=float(np.std(zk[vk&dry])); g=s0/np.sqrt(s0**2+pk.values**2); rq=rk*g; vq,zq=prepare(rq,p,tr)
    TH=thresholds(z,v,wet,OPT['target']*v.sum()/N/YEAR); TH['peak']=thresholds(zk,vk,wet,OPT['target']*vk.sum()/N/YEAR)['uniform']; TH['rpd1997']=thresholds(zq,vq,wet,OPT['target']*vq.sum()/N/YEAR)['uniform']; mdi=detection_limit(z,v,dry,TH['uniform'][0])
    V,Z=prepare(r,p,te); VK,ZK=prepare(rk,p,te); VQ,ZQ=prepare(rq,p,te); V=V&VK&VQ; one=np.ones(len(ix)); SE=dict(uniform=(Z,one),separate=(Z,one),suppress=(Z,one),peak=(ZK,one),rpd1997=(ZQ,g)); years=V.sum()/N/YEAR
    RM=thresholds(Z,V,wet,OPT['target']*years); RM['peak']=thresholds(ZK,V,wet,OPT['target']*years)['uniform']; RM['rpd1997']=thresholds(ZQ,V,wet,OPT['target']*years)['uniform']
    ok=win(V,24*N).sum(1)>=22*N; m=len(ok); rain=np.where(ok&wet[:m])[0]
    if len(rain)<100*N: return dict(excluded='starts')
    pool=np.where(ok&~wet[:m]&known[:m]&V[:m])[0]; START=dict(rain=rain,dry=np.sort(np.random.default_rng(0).choice(pool,min(len(rain),len(pool)),replace=False)))
    week=((ix-pd.Timestamp(cut)).days//7).values.clip(0); o=dict(cut=cut,exponent=e,slope=a,R2=R2,lag=L,mdi=mdi,years=float(years),n=len(rain),wet_share=float((V&wet).sum()/V.sum()),false_alarms={},thr={},miss={},weeks={},rain24={k:float(win(wet,24*N)[s].any(1).mean()) for k,s in START.items()})
    for sn,st in START.items():
        wk=week[st]; nw=wk.max()+1; o['weeks'][sn]=np.bincount(wk,minlength=nw)
        for tn,D in(('learned',TH),('rematched',RM)):
            if tn not in thresholds_used: continue
            for k in RULES:
                q,gg=SE[k]; th=np.where(wet,*D[k]); o['false_alarms'][tn,k]=count(q,V,th); o['thr'][tn,k]=D[k]
                for c,s in shapes.items():
                    s=np.repeat(s,N)
                    I=st[:,None]+np.arange(len(s)); base,t,scale,okh=q[I],th[I],gg[I]*mdi*np.array(s),V[I]&(np.array(s)>0)
                    for f in sizes: o['miss'][sn,tn,k,c,f]=np.bincount(wk,weights=~((base+f*scale>t)&okh).any(1),minlength=nw)
    return o
def best_cut(x,p):   # second test: year boundary that leaves the most data on both sides
    ok=residual(x).notna().values&roll(p,6).notna().values&warm(x.index); y={k:ok[x.index.year==k].sum()/N/YEAR for k in range(2019,2026)}; return max((min(sum(v for k,v in y.items() if k<Y),sum(v for k,v in y.items() if k>=Y)),Y) for Y in range(2020,2026))
if __name__=='__main__':
    U=json.load(open('stations_us.json')); R={}; t=time.time()
    for group in('first_test','second_test'):
        for n in U[group]:
            if group=='first_test' and n=='fl_miami': continue      # assigned to the second test
            q=us(n)
            if q is None or q[2][0]<250 or (group=='second_test' and q[2][1]<15456): R['US',n]=dict(excluded='rain',group=group); continue
            x,P,_=q; cut=(9,2023)
            if group=='second_test': cut=best_cut(x,P[0])
            R['US',n]=dict(station(x,P,f'{cut[1]}-01-01') if cut[0]>=.5 else dict(excluded='split'),group=group)
        print(group,round(time.time()-t),'s',flush=True)
    for n,x,P in finland(): R['FI',n]=dict(station(x,P,'2023-01-01'),group='first_test')
    pickle.dump(R,open('work/stations.pkl','wb')); print('done',round(time.time()-t),'s used',{w:sum(k[0]==w and 'excluded' not in z for k,z in R.items()) for w in('US','FI')})
