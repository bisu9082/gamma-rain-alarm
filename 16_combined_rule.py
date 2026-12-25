"""Combined rule: rain-based correction, separate wet and dry thresholds, half of the false alarms in wet hours. Test on Finnish data of 2026, estimates for 2023-2025 -> out/combined_rule.csv, out/combined_test.txt"""
import collections,concurrent.futures as cf,datetime as dt,glob,importlib,json,os,pickle,sys
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); G=importlib.import_module('1_download'); S={k:z for k,z in pickle.load(open('work/stations.pkl','rb')).items() if 'excluded' not in z}
RULES=(('uniform','raw','uniform',None),('rain-specific','raw','separate',None),('rain-specific, half','raw','separate',.5),('correction','corr','uniform',None),('combined','corr','separate',.5)); SIZES=(.5,.75,1.,1.25)
def download():
    os.makedirs('raw/fi2026',exist_ok=True); L=json.load(open('raw/fi/stations.json')); J=[]; t=dt.datetime(2026,4,22)
    while t<dt.datetime(2026,11,2): e=t+dt.timedelta(days=7)-dt.timedelta(minutes=10); J+=[('rad',G.RQ,[m['rad'] for m in L],'DR_PT10M_avg',t,e),('wx',G.WQ,[m['wx'] for m in L],'ri_10min',t,e)]; t+=dt.timedelta(days=7)
    def f(j):
        k,q,ids,par,a,b=j; o=f'raw/fi2026/{k}_{a:%Y-%m-%d}.npz'
        if os.path.exists(o): return 'have'
        P,V,F=G.cover(G.wfs(q,ids,starttime=f'{a:%Y-%m-%dT%H:%M:%SZ}',endtime=f'{b:%Y-%m-%dT%H:%M:%SZ}',timestep=10,parameters=par)); np.savez_compressed(o,P=P,V=V[:,F.index(par)].astype('f4')); return 'ok'
    with cf.ThreadPoolExecutor(4) as ex: print('2026 files',collections.Counter(ex.map(f,J)))
def finland():   # as in 3_analyse, extended to 2026
    def cat(k):
        Q=[]
        for f in sorted(glob.glob(f'raw/fi/{k}_*.npz')+glob.glob(f'raw/fi2026/{k}_*.npz')): z=np.load(f); Q.append(pd.DataFrame(dict(v=z['V'],lat=z['P'][:,0].round(4),lon=z['P'][:,1].round(4),t=pd.to_datetime(z['P'][:,2].astype('int64'),unit='s'))))
        return dict(list(pd.concat(Q).groupby(['lat','lon'])))
    R,W=cat('rad'),cat('wx'); ix=pd.date_range('2019-01-01','2026-12-31 23:50',freq='10min')
    for m in json.load(open('raw/fi/stations.json')):
        d=lambda k:111.2*np.hypot(m['lat']-k[0],(m['lon']-k[1])*np.cos(np.radians(m['lat'])))
        def pick(g):
            s=None
            for k in sorted([k for k in g if d(k)<=5],key=d): q=g[k].groupby('t').v.mean(); s=q if s is None else s.combine_first(q)
            return pd.Series(np.nan,index=ix) if s is None else s.reindex(ix)
        x=pick(R)*1000; p=pick(W)/6; yield m['name'],x.resample('h').mean().where(x.resample('h').count()>=4),{10*k:p.shift(k).resample('h').sum(min_count=6) for k in range(7)}
def evaluate(k,x,P,first,last):
    q=S[k]; p=P[0]; ix=x.index; tr=np.asarray((ix<q['cut'])&A.warm(ix)); te=np.asarray((ix>=first)&(ix<last)&A.warm(ix)); r=A.residual(x); wr=A.roll(p,3); wet=(wr>=1-1e-6).values; known=wr.notna().values
    pk=q['slope']*A.response(P[q['lag']],q['exponent']); rk=A.residual(x-pk).where(r.notna()); s0=float(np.std((lambda v,z:z[v&(A.roll(p,12)==0).values])(*A.prepare(rk,p,tr)))); D={}
    for nm,rr in(('raw',r),('corr',rk)):
        v,z=A.prepare(rr,p,tr); VV,Z=A.prepare(rr,p,te); D[nm]=(v,z,VV,Z)
    V=D['raw'][2]&D['corr'][2]; V&=A.prepare(rk*(s0/np.sqrt(s0**2+pk.values**2)),p,te)[0]; years=V.sum()/A.YEAR; ok=A.win(V,24).sum(1)>=22; m=len(ok); rain=np.where(ok&wet[:m])[0]
    if years<.25 or len(rain)<100: return dict(excluded=(round(float(years),2),len(rain)))
    pool=np.where(ok&~wet[:m]&known[:m]&V[:m])[0]; ST=dict(rain=rain,dry=np.sort(np.random.default_rng(0).choice(pool,min(len(rain),len(pool)),replace=False))); week=((ix-pd.Timestamp(first)).days//7).values.clip(0); o=dict(years=float(years),fa={},fa_wet={},miss={},weeks={},n={},thr={})
    for name,nm,kind,sh in RULES:
        v,z,_,Z=D[nm]; A.OPT['wet_share']=sh; th=A.thresholds(z,v,wet,A.OPT['target']*v.sum()/A.YEAR)[kind]; A.OPT['wet_share']=None; T=np.where(wet,*th); o['thr'][name]=th; o['fa'][name]=A.count(Z,V,T); o['fa_wet'][name]=A.count(Z,V&wet,T)
        for sn,st in ST.items():
            wk=week[st]; nw=wk.max()+1; o['weeks'][sn]=np.bincount(wk,minlength=nw); o['n'][sn]=len(st)
            for c,s in A.SHAPES.items():
                s=np.array(s); I=st[:,None]+np.arange(len(s)); b,t,okh=Z[I],T[I],V[I]&(s>0)
                for f in SIZES: o['miss'][sn,name,c,f]=np.bincount(wk,weights=~((b+f*q['mdi']*s>t)&okh).any(1),minlength=nw)
    return o
def interval(O,sn,a,b,c,f,B=5000):   # as in 4_tables.py; a minus b
    K=list(O.values()); D=[z['miss'][sn,a,c,f]-(z['miss'][sn,b,c,f] if b else 0) for z in K]; d=np.array([v.sum()/z['n'][sn] for v,z in zip(D,K)]); g=np.random.default_rng(1); I=g.integers(0,len(K),(B,len(K))); X=100*d[I].mean(1); W=[]
    for v,z in zip(D,K): N=z['weeks'][sn]; u=np.where(N>0)[0]; m=g.multinomial(len(u),np.ones(len(u))/len(u),size=1000); W.append(100*(m@v[u])/(m@N[u]))
    W=np.array(W); C=W[I,g.integers(0,1000,I.shape)].mean(1); L=np.quantile(W,[.025,.975],axis=1); return 100*d.mean(),min(np.quantile(X,.025),np.quantile(C,.025)),max(np.quantile(X,.975),np.quantile(C,.975)),int((L[0]>0).sum()),int((L[1]<0).sum()),len(K)
if __name__=='__main__':
    download(); F=[(n,x,P) for n,x,P in finland() if ('FI',n) in S]; OLD={('FI',n):evaluate(('FI',n),x,P,'2023-01-01','2026-01-01') for n,x,P in F}
    for k in S:
        if k[0]=='US': x,P,_=A.us(k[1]); OLD[k]=evaluate(k,x,P,S[k]['cut'],'2026-01-01')
    M=dict(uniform='uniform',correction='peak'); M['rain-specific']='separate'; bad=sum((OLD[k]['miss'][sn,a,c,f]!=S[k]['miss'][sn,'learned',b,c,f]).any() if len(OLD[k]['miss'][sn,a,c,f])==len(S[k]['miss'][sn,'learned',b,c,f]) else 1 for k in S for a,b in M.items() for sn in('rain','dry') for c in A.SHAPES for f in SIZES); print('main analysis 2023-2025 reproduced, differing entries',bad)
    if bad: sys.exit('stop: not reproduced, 2026 not evaluated')
    pickle.dump(OLD,open('work/combined_old.pkl','wb')); NEW={('FI',n):evaluate(('FI',n),x,P,'2026-01-01','2027-01-01') for n,x,P in F}; pickle.dump(NEW,open('work/combined_2026.pkl','wb'))
    X={k:z['excluded'] for k,z in NEW.items() if 'excluded' in z}; NEW={k:z for k,z in NEW.items() if 'excluded' not in z}; L=[f"Finland 2026: {len(NEW)} stations, excluded {X}, starts in rain {sum(z['n']['rain'] for z in NEW.values())}, years {sum(z['years'] for z in NEW.values()):.1f}"]; fm=lambda t:'%.1f [%.1f, %.1f], stations worse %d, better %d of %d'%t
    n1=interval(NEW,'dry','combined','uniform','c1',1.); n2=interval(NEW,'rain','combined','uniform','c1',1.); n3=interval(NEW,'rain','combined','rain-specific','c1',1.); n4=interval(NEW,'rain','combined','uniform','c6',.75); fa={r[0]:sum(z['fa'][r[0]] for z in NEW.values()) for r in RULES}; q=fa['combined']/fa['uniform']
    for a,t,p in(('N1 dry start, 1 h, limit: combined minus uniform',n1,n1[2]<0),('N2 rain, 1 h, limit: combined minus uniform, upper limit below 10',n2,n2[2]<10),('N3 rain, 1 h, limit: combined minus rain-specific',n3,n3[2]<0),('N4 rain, 6 h, 0.75: combined minus uniform',n4,n4[2]<0)): L.append(f"{a}: {fm(t)} -> {'passed' if p else 'FAILED'}")
    L.append(f"N5 false alarms {fa}, ratio {q:.2f} -> {'passed' if q<=1.25 else 'FAILED'}"); T=[]
    for w,per,O in(('FI','2026',NEW),('FI','2023-2025',{k:z for k,z in OLD.items() if k[0]=='FI'}),('US','2023-2025',{k:z for k,z in OLD.items() if k[0]=='US'})):
        for r in RULES:
            fa_=sum(z['fa'][r[0]] for z in O.values())/sum(z['years'] for z in O.values())
            for sn in('rain','dry'):
                for c in A.SHAPES:
                    for f in SIZES: m=(100*np.mean([z['miss'][sn,r[0],c,f].sum()/z['n'][sn] for z in O.values()]),); T.append((w,per,r[0],sn,c,f,m[0],*(interval(O,sn,r[0],'uniform',c,f)[:5] if r[0]!='uniform' else (0,)*5),fa_))
    pd.DataFrame(T,columns='country period rule start release size missed_pct diff lo hi stations_worse stations_better false_alarms_per_year'.split()).round(3).to_csv('out/combined_rule.csv',index=False); open('out/combined_test.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
