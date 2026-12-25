# Survey of the 2026 rain files before the second deviation was fixed: availability, unit and timing of the 5-minute precipitation. No dose rate is read. Run from the repository folder: PYTHONPATH=. python prereg/survey_5min_precipitation.py
import importlib,sys,os,json,pickle,subprocess,concurrent.futures as cf,numpy as np,pandas as pd
sys.argv=['x']; M=importlib.import_module('19_combined_us2026'); A=M.A; G=M.G
def get(n):
    o=f'raw/ghcnh/{n}_2026_5min.csv.gz'
    if not os.path.exists(o):
        t=o[:-7]+'.psv'; r=M.curl(f"https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access/by-year/2026/psv/GHCNh_USW000{G[n]['id'][6:]}_2026.psv",t)
        if r!='200': return n,None
        pd.read_csv(t,sep='|',dtype=str,usecols=lambda c:c in('DATE','precipitation','precipitation_Report_Type','precipitation_5_minute','precipitation_5_minute_Report_Type','precipitation_5_minute_Measurement_Code'),low_memory=False).to_csv(o,index=False); os.remove(t)
    return n,o
with cf.ThreadPoolExecutor(4) as ex: F=dict(ex.map(get,M.NAMES))
R=[]
for n in M.NAMES:
    if F[n] is None: R.append(dict(station=n)); continue
    d=pd.read_csv(F[n],dtype=str); d['t']=pd.to_datetime(d.DATE); d=d[(d.t>='2026-05-01')&(d.t<'2026-11-01')]; d['v']=pd.to_numeric(d.precipitation,errors='coerce'); d['f']=pd.to_numeric(d.precipitation_5_minute,errors='coerce'); mm=int(A.gauge(n).t.dt.minute.mode()[0])
    f=d[d.f.notna()]; five=f.set_index('t').f; hrs=five.groupby(five.index.floor('h')).count()
    # rainy hours only (hourly FM15 value > 1 mm): which 60-minute window of 5-minute values matches the hourly value best
    q=d[(d.precipitation_Report_Type.fillna('').str.strip()=='FM15')&(d.v>1)]; best={}
    for lab,off in(('clock hour',None),('60 min to the report',0),('60 min to report+5',5),('60 min to report-5',-5)):
        s=[]
        for t,v in zip(q.t,q.v):
            a,b=(t.floor('h'),t.floor('h')+pd.Timedelta(minutes=59)) if off is None else (t+pd.Timedelta(minutes=off-59),t+pd.Timedelta(minutes=off)); w=five[a:b]
            if len(w)>=11: s.append((v,w.sum()))
        s=np.array(s); best[lab]=(len(s),float(np.median(np.abs(s[:,1]-s[:,0])/s[:,0])) if len(s) else np.nan,float(np.median(s[:,1]/s[:,0])) if len(s) else np.nan)
    R.append(dict(station=n,minute=mm,five_min_values=len(f),share_hours_with_11=float((hrs>=11).sum()/4416),five_min_minutes=str(sorted(f.t.dt.minute.value_counts().head(3).index.tolist())),zeros=float((f.f==0).mean()) if len(f) else np.nan,codes=str(f.precipitation_5_minute_Report_Type.value_counts().head(2).to_dict()),**{k+' n':v[0] for k,v in best.items()},**{k+' relerr':v[1] for k,v in best.items()},**{k+' ratio':v[2] for k,v in best.items()}))
D=pd.DataFrame(R); D.to_csv('prereg/survey_5min_precipitation.csv',index=False); pd.set_option('display.width',250); print(D.describe().round(3).T[['count','min','25%','50%','75%','max']].to_string()); print(D.codes.value_counts().head(5)); print(D.five_min_minutes.value_counts().head(4)); print(D[D.share_hours_with_11<.8][['station','five_min_values','share_hours_with_11']].to_string())
