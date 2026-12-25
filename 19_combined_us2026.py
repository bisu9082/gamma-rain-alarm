"""The combined rule in the United States, May to October 2026, with rain from GHCNh -> out/combined_us2026.csv, out/combined_us2026_test.txt
Criteria and pre-checks were fixed before any file of 2026 was downloaded. Run after 16_combined_rule.py.
  python 19_combined_us2026.py precheck   (GHCNh 2025 against the rain record of the main analysis; nothing of 2026 is read)
  python 19_combined_us2026.py verify     (rain of 2026 only: the amended reading against the 6 h totals)
  python 19_combined_us2026.py test       (dose rate of 2026, evaluated once)
Deviation from the fixed plan: from September 2025 GHCNh leaves the hourly precipitation empty when none fell.
For 2026 an hour with a routine report and no value is read as 0 mm (rain2026). This was fixed before any result of 2026."""
import concurrent.futures as cf,importlib,json,os,pickle,re,subprocess,sys
import numpy as np,pandas as pd
M=importlib.import_module('16_combined_rule'); A=M.A; S={k:z for k,z in M.S.items() if k[0]=='US'}; G=json.load(open('raw/isd/stations.json')); NAMES=sorted(k[1] for k in S)
H=pd.date_range('2019-01-01','2026-12-31 23:00',freq='h'); T0=H[0]; SC=(('rain','c1',1.),('rain','c6',.75),('dry','c1',1.),('dry','c1',.5))
def curl(u,o):
    r=subprocess.run(['curl','-sL','--retry','3','-m','900','-A','Mozilla/5.0','-o',o,'-w','%{http_code}',u],capture_output=True,text=True).stdout; return r
def ghcnh(n,y):
    o=f'raw/ghcnh/{n}_{y}.csv.gz'
    if not os.path.exists(o):
        os.makedirs('raw/ghcnh',exist_ok=True); t=o[:-7]+'.psv'; r=curl(f"https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access/by-year/{y}/psv/GHCNh_USW000{G[n]['id'][6:]}_{y}.psv",t)
        if r!='200': return None
        pd.read_csv(t,sep='|',dtype=str,usecols=lambda c:c in('DATE','precipitation','precipitation_Report_Type','precipitation_Quality_Code','precipitation_Measurement_Code'),low_memory=False).to_csv(o,index=False); os.remove(t)
    d=pd.read_csv(o,dtype=str); d=d[d.precipitation_Report_Type.fillna('').str.strip()=='FM15']; return pd.DataFrame(dict(t=pd.to_datetime(d.DATE),v=pd.to_numeric(d.precipitation,errors='coerce')))
def raw2026(n):
    o=f'raw/ghcnh/{n}_2026_5min.csv.gz'
    if not os.path.exists(o):
        t=o[:-7]+'.psv'; r=curl(f"https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access/by-year/2026/psv/GHCNh_USW000{G[n]['id'][6:]}_2026.psv",t)
        if r!='200': return None
        pd.read_csv(t,sep='|',dtype=str,usecols=lambda c:c in('DATE','precipitation','precipitation_Report_Type','precipitation_5_minute','precipitation_5_minute_Report_Type','precipitation_5_minute_Measurement_Code'),low_memory=False).to_csv(o,index=False); os.remove(t)
    d=pd.read_csv(o,dtype=str); d['t']=pd.to_datetime(d.DATE); d['v']=pd.to_numeric(d.precipitation,errors='coerce'); d['f']=pd.to_numeric(d.precipitation_5_minute,errors='coerce'); d['fm15']=d.precipitation_Report_Type.fillna('').str.strip()=='FM15'; return d
def rain2026(n):
    """hourly rain of 2026 under the amended reading; returns (reports as t,v ; hours read as 0 mm ; the raw file ; routine minute)"""
    d=raw2026(n)
    if d is None: return None,None,None,None
    mm=int(A.gauge(n).t.dt.minute.mode()[0]); h=d.t.dt.floor('h'); H6=pd.date_range('2026-01-01','2026-12-31 23:00',freq='h')
    a=d[d.fm15&d.v.notna()].groupby(h).v.max().reindex(H6); other=(d[~d.fm15&(d.v>0)].groupby(h).size().reindex(H6).fillna(0)>0); routine=(d[(d.t.dt.minute-mm).abs()<=3].groupby(h).size().reindex(H6).fillna(0)>0)
    v=a.copy(); z=a.isna()&~other&routine; v[z]=0.; return pd.DataFrame(dict(t=H6+pd.Timedelta(minutes=mm),v=v.values)),z,d,mm
def verify():
    """the amended reading against the 5-minute precipitation of the same file (second deviation; criteria fixed before this was run)"""
    R=[]
    with cf.ThreadPoolExecutor(4) as ex: list(ex.map(raw2026,NAMES))
    for n in NAMES:
        P,z,d,mm=rain2026(n)
        if P is None or d.f.notna().sum()==0: R.append((n,0,np.nan,0,np.nan,np.nan)); continue
        f=d[d.f.notna()]; key=(f.t-pd.Timedelta(minutes=mm)).dt.ceil('h'); g=f.groupby(key).f.agg(['sum','count']).reindex(z.index); w=(z.index>='2026-05-01')&(z.index<'2026-11-01')&(g['count']>=11).values; wetf=(g['sum']>.3).values
        na=int((w&z.values).sum()); nb=int((w&wetf).sum()); R.append((n,na,float((w&z.values&wetf).sum()/na) if na else np.nan,nb,float((w&wetf&z.values).sum()/nb) if nb else np.nan,float(pd.Series(P.v.values)[(z.index>='2026-05-01')&(z.index<'2026-11-01')].notna().mean())))
    D=pd.DataFrame(R,columns='station hours_read_as_zero share_of_them_with_rain hours_with_rain share_of_them_read_as_zero share_hours_known'.split()); D.round(5).to_csv('out/combined_us2026_verify.csv',index=False); ok=(D.hours_read_as_zero>=500)&(D.share_of_them_with_rain<=.005)&(D.hours_with_rain>=20)&(D.share_of_them_read_as_zero<=.05); keep=[('US',n) for n in D[ok].station]; pickle.dump(keep,open('work/us2026_keep_v.pkl','wb'))
    L=[f"V1a and V1b: stations passing both: {len(keep)} of {len(D)}; without 5-minute precipitation: {int((D.hours_read_as_zero==0).sum())}",f"hours read as 0 mm with 5-minute values, all stations: {int(D.hours_read_as_zero.sum())}; with rain in the 5-minute values: {int(round((D.hours_read_as_zero*D.share_of_them_with_rain).sum()))}",f"hours with rain in the 5-minute values, all stations: {int(D.hours_with_rain.sum())}; read as 0 mm: {int(round((D.hours_with_rain*D.share_of_them_read_as_zero).sum()))}; median share by station {D.share_of_them_read_as_zero.median():.4f}, largest {D.share_of_them_read_as_zero.max():.4f}",f"V2: at least 40 stations -> {'passed' if len(keep)>=40 else 'FAILED'}"]
    open('out/combined_us2026_verify.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L)); print(D[~ok].to_string())
def records(n,rain,dose2026=None,seed=0):
    """as us() in 3_analyse.py, on an index that runs to the end of 2026"""
    P=rain; h=P.groupby(P.t.dt.floor('h')).v.max(); mm=int(P.t.dt.minute.mode()[0]); g=A.radnet(n).reindex(H)
    if dose2026 is not None: g=g.combine_first(dose2026.reindex(H))
    h=h.reindex(pd.date_range('2018-12-31','2027-01-01 23:00',freq='h')); e=(h.index-T0).total_seconds().values/60+mm; T=(H-T0).total_seconds().values/60+g.m.interpolate().bfill().ffill().values; E=np.r_[e[0]-60,e]
    def r(lag):
        f=lambda v:(lambda C:np.interp(T-lag,E,C)-np.interp(T-lag-60,E,C))(np.r_[0,np.cumsum(v)]); return pd.Series(np.where(f(h.isna().astype(float).values)>1e-6,np.nan,f(h.fillna(0).values)),index=H)
    return g.x+np.random.default_rng(seed).uniform(-.5,.5,len(g)),{L:r(L) for L in A.LAGS}
def means(O,keys):
    return {(r[0],)+c:100*np.mean([O[k]['miss'][c[0],r[0],c[1],c[2]].sum()/O[k]['n'][c[0]] for k in keys]) for r in M.RULES for c in SC}
OLD=pickle.load(open('work/combined_old.pkl','rb'))
def precheck():
    R=[]; P3={}
    for n in NAMES:
        P=A.gauge(n); a=P.groupby(P.t.dt.floor('h')).v.max(); g=ghcnh(n,2025); end=a.dropna().index.max()
        if g is None or g.v.notna().sum()==0: R.append((n,np.nan,0,np.nan)); continue
        b=g.groupby(g.t.dt.floor('h')).v.max(); ix=pd.date_range('2025-05-01',end.floor('h'),freq='h'); u,v=a.reindex(ix),b.reindex(ix); ok=u.notna()&v.notna(); R.append((n,float(np.corrcoef(u[ok],v[ok])[0,1]),int(ok.sum()),float((u[ok]-v[ok]).abs().max())))
        if R[-1][1]>=.9:
            mix=pd.concat([P[P.t<'2025-01-01'],g[g.t<=P.t[P.v.notna()].max()]]); x,PP=records(n,mix); P3['US',n]=M.evaluate(('US',n),x,PP,S['US',n]['cut'],'2026-01-01')
    D=pd.DataFrame(R,columns='station r hours_compared largest_difference_mm'.split()); D.round(4).to_csv('out/combined_us2026_precheck.csv',index=False); keep=[('US',n) for n in D[D.r>=.9].station]; pickle.dump(keep,open('work/us2026_keep.pkl','wb'))
    a,b=means(OLD,keep),means(P3,keep); d=max(abs(a[k]-b[k]) for k in a); L=[f"P1: stations with correlation of hourly rain >= 0.90: {len(keep)} of {len(D)}; lowest correlation {D.r.min():.4f}; largest difference {D.largest_difference_mm.max():.2f} mm",f"P2: at least 40 stations -> {'passed' if len(keep)>=40 else 'FAILED'}",f"P3: largest change of a mean share of missed releases (5 rules x 4 releases) when the rain of 2025 comes from GHCNh: {d:.3f} points (limit 3.0) -> {'passed' if d<=3 else 'FAILED'}"]
    open('out/combined_us2026_precheck.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L)); return len(keep)>=40 and d<=3
def dose2026(n):
    """hourly dose rate of 2026 from the RadNet query service, in the layout of radnet() in 3_analyse.py"""
    import zipfile,urllib.parse
    o=f'raw/radnet2026/{n}.csv'
    if not os.path.exists(o):
        os.makedirs('raw/radnet2026',exist_ok=True); f=[x for x in zipfile.ZipFile(f'raw/radnet/{n}.zip').namelist() if x.endswith('.csv')][-1].split('/')[-1]; st,city=f[:2],f[3:-9].replace('_',' ')
        r=curl(f"https://radnet.epa.gov/cdx-radnet-rest/api/rest/csv/2026/fixed/{st}/{urllib.parse.quote(city)}",o)
        if r!='200': os.path.exists(o) and os.remove(o); return None
    try: d=pd.read_csv(o,low_memory=False)
    except Exception: return None
    d.columns=[c.strip() for c in d.columns]; k=[c for c in d.columns if c.startswith('DOSE')]
    if not k or 'SAMPLE COLLECTION TIME' not in d: return None
    q=pd.DataFrame(dict(t=pd.to_datetime(d['SAMPLE COLLECTION TIME'],format='%m/%d/%Y %H:%M:%S',errors='coerce'),x=pd.to_numeric(d[k[0]],errors='coerce'))).dropna().sort_values('t'); q=q[(q.t>='2026-01-01')&(q.t<'2027-01-01')]
    if not len(q): return None
    h=q.t.dt.floor('h'); return pd.DataFrame(dict(x=q.x,m=(q.t-h).dt.total_seconds()/60)).groupby(h).mean()
def test():
    keep=[k for k in pickle.load(open('work/us2026_keep.pkl','rb')) if k in pickle.load(open('work/us2026_keep_v.pkl','rb'))]; assert open('out/combined_us2026_precheck.txt').read().count('passed')==2 and 'V2: at least 40 stations -> passed' in open('out/combined_us2026_verify.txt').read()
    with cf.ThreadPoolExecutor(4) as ex: D2=dict(zip([k[1] for k in keep],ex.map(dose2026,[k[1] for k in keep])))
    R2={k[1]:rain2026(k[1])[0] for k in keep}
    CHK={}; NEW={}; note={}
    for k in keep:
        n=k[1]; P=A.gauge(n)
        if D2[n] is None or R2[n] is None or R2[n].v.notna().sum()==0: note[n]='no dose rate of 2026' if D2[n] is None else 'no rain of 2026'; continue
        x,PP=records(n,pd.concat([P,R2[n].dropna()]),D2[n]); CHK[k]=M.evaluate(k,x,PP,S[k]['cut'],'2026-01-01'); NEW[k]=M.evaluate(k,x,PP,'2026-01-01','2027-01-01')
    bad=sum((CHK[k]['miss'][q]!=OLD[k]['miss'][q]).any() if len(CHK[k]['miss'][q])==len(OLD[k]['miss'][q]) else 1 for k in CHK for q in CHK[k]['miss']); print('2023-2025 reproduced on the longer index, differing entries',bad)
    if bad: sys.exit('stop: not reproduced, 2026 not reported')
    pickle.dump(NEW,open('work/combined_us2026.pkl','wb')); X={k[1]:z['excluded'] for k,z in NEW.items() if 'excluded' in z}; N={k:z for k,z in NEW.items() if 'excluded' not in z}; fm=lambda t:'%.1f [%.1f, %.1f], stations worse %d, better %d of %d'%t
    L=[f"United States 2026: {len(N)} stations of {len(keep)}; without files {note}; excluded (years, starts in rain) {X}; starts in rain {sum(z['n']['rain'] for z in N.values())}, years {sum(z['years'] for z in N.values()):.1f}"]
    n1=M.interval(N,'dry','combined','uniform','c1',1.); n2=M.interval(N,'rain','combined','uniform','c1',1.); n3=M.interval(N,'rain','combined','rain-specific','c1',1.); n4=M.interval(N,'rain','combined','uniform','c6',.75); fa={r[0]:sum(z['fa'][r[0]] for z in N.values()) for r in M.RULES}; q=fa['combined']/fa['uniform']
    for a,t,p in(('N1 dry start, 1 h, limit: combined minus uniform',n1,n1[2]<0),('N2 rain, 1 h, limit: combined minus uniform, upper limit below 10',n2,n2[2]<10),('N3 rain, 1 h, limit: combined minus rain-specific',n3,n3[2]<0),('N4 rain, 6 h, 0.75: combined minus uniform',n4,n4[2]<0)): L.append(f"{a}: {fm(t)} -> {'passed' if p else 'FAILED'}")
    L.append(f"N5 false alarms {fa}, ratio {q:.2f} -> {'passed' if q<=1.25 else 'FAILED'}"); T=[]; Y=sum(z['years'] for z in N.values())
    for r in M.RULES:
        for sn in('rain','dry'):
            for c in A.SHAPES:
                for f in M.SIZES: T.append(('US','2026',r[0],sn,c,f,100*np.mean([z['miss'][sn,r[0],c,f].sum()/z['n'][sn] for z in N.values()]),*(M.interval(N,sn,r[0],'uniform',c,f)[:5] if r[0]!='uniform' else (0,)*5),fa[r[0]]/Y))
    pd.DataFrame(T,columns='country period rule start release size missed_pct diff lo hi stations_worse stations_better false_alarms_per_year'.split()).round(3).to_csv('out/combined_us2026.csv',index=False); open('out/combined_us2026_test.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
if __name__=='__main__':
    if sys.argv[1:]==['precheck']: precheck()
    elif sys.argv[1:]==['verify']: verify()
    elif sys.argv[1:]==['test']: test()
