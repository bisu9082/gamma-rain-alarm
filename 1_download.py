"""Download every raw file from the public sources into ./raw (about 0.4 GB kept). Restartable: existing files are skipped."""
import collections,concurrent.futures as cf,datetime as dt,io,json,os,re,time,urllib.error,urllib.parse,urllib.request,subprocess,sys
import numpy as np,pandas as pd
YEARS=range(2019,2026); US=json.load(open('stations_us.json')); ICAO={**US['second_test'],**US['first_test']}
FMI='https://opendata.fmi.fi/wfs?'; RQ='stuk::observations::external-radiation::multipointcoverage'; WQ='fmi::observations::weather::multipointcoverage'
DEV={'103177','103245','103280','103308','103399','104795'}   # Finnish stations used while developing the method
def curl(url,out): 
    r=subprocess.run(['curl','-sL','--retry','3','-m','600','-A','Mozilla/5.0','-o',out+'.part','-w','%{http_code}',url],capture_output=True,text=True).stdout
    if r=='200': os.replace(out+'.part',out); return 'ok'
    if os.path.exists(out+'.part'): os.remove(out+'.part')
    return f'http {r}'
def radnet():
    os.makedirs('raw/radnet',exist_ok=True); curl('https://www.epa.gov/radnet/radnet-csv-file-downloads','raw/radnet/index.html'); h=open('raw/radnet/index.html',errors='replace').read()
    Z={re.sub(r'_\d{4}-\d{4}.*$','',u.split('/')[-1][:-4]):u for u in re.findall(r'href="(https://www.epa.gov/system/files/other-files/[^"]*\.zip)"',h)}
    miss=[n for n in ICAO if n not in Z]; print('radnet stations',len(Z),'not on the page',miss)
    f=lambda n:'have' if os.path.exists(f'raw/radnet/{n}.zip') else curl(Z[n],f'raw/radnet/{n}.zip')
    with cf.ThreadPoolExecutor(4) as ex: print('radnet',collections.Counter(ex.map(f,[n for n in ICAO if n in Z])))
def gauges():
    os.makedirs('raw/isd',exist_ok=True); curl('https://noaa-isd-pds.s3.amazonaws.com/isd-history.csv','raw/isd/isd-history.csv'); h=pd.read_csv('raw/isd/isd-history.csv',dtype=str); S={}
    for n,k in ICAO.items():
        q=h[h.ICAO==k].sort_values('END'); cur=q[q.END>='20250101']; q=(cur if len(cur) else q).iloc[-1]; S[n]=dict(icao=k,id=q.USAF+q.WBAN,lat=float(q.LAT),lon=float(q.LON))
    json.dump(S,open('raw/isd/stations.json','w'),indent=0)
    def f(a):
        n,y=a; o=f'raw/isd/{n}_{y}.csv.gz'
        if os.path.exists(o): return 'have'
        r=curl(f"https://noaa-global-hourly-pds.s3.amazonaws.com/{y}/{S[n]['id']}.csv",o+'.tmp')
        if r!='ok': return r
        d=pd.read_csv(o+'.tmp',usecols=lambda c:c in('DATE','REPORT_TYPE','AA1'),dtype=str,low_memory=False); d[d.REPORT_TYPE.str.strip()=='FM-15'].to_csv(o,index=False); os.remove(o+'.tmp'); return 'ok'
    with cf.ThreadPoolExecutor(6) as ex: print('gauges',collections.Counter(ex.map(f,[(n,y) for n in S for y in YEARS])))
def wfs(q,ids=(),**k):
    a=[('service','WFS'),('version','2.0.0'),('request','getFeature'),('storedquery_id',q)]+list(k.items())+[('fmisid',i) for i in ids]
    for n in range(6):
        try: return urllib.request.urlopen(FMI+urllib.parse.urlencode(a),timeout=180).read().decode()
        except Exception as e: err=str(e); time.sleep(10*(n+1))
    raise RuntimeError(err)
def cover(s):
    t=lambda p:np.array([l.split() for l in re.search(p,s,re.S)[1].strip().split('\n')],float)
    return t(r'<gmlcov:positions>(.*?)</'),t(r'doubleOrNilReasonTupleList>(.*?)</'),re.findall(r'field name="([^"]*)"',s)
def sites(s): return list(zip([x.strip() for x in re.findall(r'stationcode/fmisid">\s*([^<]*)',s)],re.findall(r'locationcode/name">([^<]*)',s),[(float(a),float(b)) for a,b in re.findall(r'<gml:pos>\s*([\d.]+) ([\d.]+)',s)]))
def finland():
    os.makedirs('raw/fi',exist_ok=True)
    if not os.path.exists('raw/fi/stations.json'):
        R=sites(wfs(RQ,starttime='2024-06-01T00:00:00Z',endtime='2024-06-01T00:10:00Z',timestep=10)); w=wfs('fmi::observations::weather::hourly::multipointcoverage',starttime='2024-06-01T06:00:00Z',endtime='2024-06-01T12:00:00Z',bbox='19,59,32,71'); P,V,F=cover(w); j=F.index('PRA_PT1H_ACC')
        good={(round(p[0],4),round(p[1],4)) for p,v in zip(P,V) if np.isfinite(v[j])}; W=[z for z in sites(w) if (round(z[2][0],4),round(z[2][1],4)) in good]
        def d(a,b): a,b=np.radians(a),np.radians(b); return 6371*np.hypot(a[0]-b[0],(a[1]-b[1])*np.cos((a[0]+b[0])/2))
        M=[]
        for i,n,p in R: g=min(W,key=lambda z:d(z[2],p)); M.append(dict(rad=i,name=n,lat=p[0],lon=p[1],wx=g[0],km=float(d(g[2],p))))
        flat=lambda a,b:111.2*np.hypot(a['lat']-b['lat'],(a['lon']-b['lon'])*np.cos(np.radians(a['lat']))); U=[m for m in M if m['rad'] in DEV]; S={}
        for m in sorted(M,key=lambda m:m['km']):   # gauge within 3 km, more than 30 km from development stations, one station per gauge
            if m['km']<=3 and min(flat(m,u) for u in U)>30 and m['wx'] not in S: S[m['wx']]=m
        json.dump(list(S.values()),open('raw/fi/stations.json','w'),ensure_ascii=False,indent=0)
    S=json.load(open('raw/fi/stations.json')); print('finland stations',len(S)); J=[]
    for y in YEARS:
        t=dt.datetime(y,4,22)
        while t<dt.datetime(y,11,2):
            e=t+dt.timedelta(days=7)-dt.timedelta(minutes=10); J+=[('rad',RQ,[m['rad'] for m in S],'DR_PT10M_avg',t,e),('wx',WQ,[m['wx'] for m in S],'ri_10min',t,e)]; t+=dt.timedelta(days=7)
    def f(j):
        k,q,ids,par,a,b=j; o=f'raw/fi/{k}_{a:%Y-%m-%d}.npz'
        if os.path.exists(o): return 'have'
        P,V,F=cover(wfs(q,ids,starttime=f'{a:%Y-%m-%dT%H:%M:%SZ}',endtime=f'{b:%Y-%m-%dT%H:%M:%SZ}',timestep=10,parameters=par)); np.savez_compressed(o,P=P,V=V[:,F.index(par)].astype('f4')); return 'ok'
    with cf.ThreadPoolExecutor(8) as ex: print('finland',collections.Counter(ex.map(f,J)),'of',len(J))
def fukushima():
    os.makedirs('raw/fukushima',exist_ok=True)
    for u in('https://www.pref.fukushima.lg.jp/sec_file/monitoring/m-3/20-50km0312-0331.pdf','https://okumuralab.org/mirror/www.pref.fukushima.jp/j/7houbu36.pdf'): o='raw/fukushima/'+u.split('/')[-1]; print(o,'have' if os.path.exists(o) else curl(u,o))
if __name__=='__main__':
    t=time.time()
    for f in(fukushima,radnet,finland,gauges): f(); print(f.__name__,'done',round(time.time()-t),'s',flush=True)
