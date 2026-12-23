"""Pre-specified tests on station-level intervals, ablation of the rain-peak model, and sensitivity runs -> out/confirmatory.txt, out/supplement.csv"""
import importlib,pickle,json,time
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}; BASE=dict(A.OPT); t0=time.time()
def ci(z,k,c):   # one station, weeks resampled
    v=z['miss']['rain','learned',k,c,.75]-z['miss']['rain','learned','uniform',c,.75]; N=z['weeks']['rain']; u=np.where(N>0)[0]; W=np.random.default_rng(7).multinomial(len(u),np.ones(len(u))/len(u),size=1000); return np.quantile((W@v[u])/(W@N[u]),[.025,.975])
C=('c1','c3','c6','c12','c24'); L=[]
for w,g in(('US','first_test'),('FI','first_test'),('US','second_test')):
    K=[z for a,z in S.items() if a[0]==w and z['group']==g]; f=lambda K:(sum(ci(z,'peak','c6')[1]<0 for z in K),sum(any(ci(z,'peak',c)[0]>0 for c in C) for z in K),len(K)); b,x,n=f(K)
    L.append(f"{w} {g}: peak removal better at 6 h {b}/{n}, worse at some duration {x}/{n}; rain-specific worse at 1 h {sum(ci(z,'separate','c1')[0]>0 for z in K)}/{n}, better at 24 h {sum(ci(z,'separate','c24')[1]<0 for z in K)}/{n}")
    if g=='second_test': H=[z for z in K if z['R2']>=.3]; L.append('  R2>=0.3 only: better %d, worse %d of %d'%f(H))
SM={c:A.SHAPES[c] for c in A.SHAPES}; CO={c:v for c,v in SM.items() if c in C}; V={'no decay':dict(decay=False),'linear':dict(exponents=(1.,)),'rain shifted 14 d':dict(rain_shift_h=336),'4 per year':dict(target=4),'24 per year':dict(target=24),'0.2 mm in 1 h':dict(wet_hours=1,wet_mm=.2),'0.2 mm in 3 h':dict(wet_mm=.2),'1 mm in 6 h':dict(wet_hours=6),'seed 1':dict(seed=1)}
O={}; FORM={'triangle 6 h':[1/3,2/3,1,1,2/3,1/3],'rise 1 h, half-life 8 h':[.5]+[2**(-k/8) for k in range(23)],'three 1 h pulses':[1,0,0,1,0,0,1]}   # synthetic varying releases named in the first test
def go(name,w,n,x,P,cut,sh=SM,sizes=(.75,1.)): O[name,w,n]=A.station(x,P,cut,sh,sizes,('learned',))
def extra(w,n,x,P,cut): A.OPT.update(BASE); go('varying releases',w,n,x,P,cut,FORM,(.75,)); go('10 nSv/h',w,n,x,P,cut,CO,(10/S[w,n]['mdi'],)); z=O['10 nSv/h',w,n]; z['miss']={q[:4]+(-1.,):v for q,v in z['miss'].items()}   # size -1 marks the fixed 10 nSv/h
for (w,n),z in S.items():
    if w!='US': continue
    x,P,_=A.us(n); extra(w,n,x,P,z['cut'])
    for name,o in V.items(): A.OPT.update({**BASE,**o}); go(name,w,n,A.us(n,1)[0] if name=='seed 1' else x,P,z['cut'])
print('US',round(time.time()-t0),'s',flush=True)
for n,x,P in A.finland():
    if ('FI',n) not in S: continue
    extra('FI',n,x,P,'2023-01-01')
    for name,o in V.items(): A.OPT.update({**BASE,**o}); go(name,'FI',n,x,P,'2023-01-01')
    A.OPT.update(BASE); go('rounded to 1 nSv/h','FI',n,x.round()+np.random.default_rng(1).uniform(-.5,.5,len(x)),P,'2023-01-01')
A.N=6
for n,x,P in A.finland(ten_min=True):
    if ('FI',n) in S: go('10 min data','FI',n,x,P,'2023-01-01',CO)
print('all',round(time.time()-t0),'s'); pickle.dump(O,open('work/supplement.pkl','wb')); T=[]
for name in dict.fromkeys(k[0] for k in O):
    for w in('US','FI'):
        K=[z for k,z in O.items() if k[:2]==(name,w)]
        if K:
            for q in K[0]['miss']: T.append((name,w,q[0],q[2],q[3],q[4],100*np.mean([z['miss'][q].sum()/z['n'] for z in K]),100*np.mean([(z['miss'][q]-z['miss'][q[0],q[1],'uniform',q[3],q[4]]).sum()/z['n'] for z in K])))
pd.DataFrame(T,columns='run country start rule release size missed_pct diff'.split()).round(3).to_csv('out/supplement.csv',index=False)
for w,g in(('US','first_test'),('FI','first_test')):
    K=[z for k,z in O.items() if k[:2]==('varying releases',w) and S[k[1:]]['group']==g]
    for c in FORM:
        d=np.array([(z['miss']['rain','learned','peak',c,.75]-z['miss']['rain','learned','uniform',c,.75]).sum()/z['n'] for z in K]); b=100*d[np.random.default_rng(1).integers(0,len(d),(5000,len(d)))].mean(1); L.append(f"{w} {g}: peak removal minus uniform, {c}: {100*d.mean():.1f} [{np.quantile(b,.025):.1f}, {np.quantile(b,.975):.1f}]")
    F={k:sum(z['false_alarms']['learned',k] for a,z in S.items() if a[0]==w and z['group']==g) for k in('uniform','peak')}; L.append(f"{w} {g}: false alarms peak removal {F['peak']}, uniform {F['uniform']}, ratio {F['peak']/F['uniform']:.2f}")
H=[z for z in S.values() if z['group']=='second_test']; e=lambda z:100*(z['miss']['rain','learned','peak','c6',.75]-z['miss']['rain','learned','uniform','c6',.75]).sum()/z['n']; lo=np.array([e(z) for z in H if z['R2']<.3]); hi=np.array([e(z) for z in H if z['R2']>=.3]); rng=np.random.default_rng(1); b=lo[rng.integers(0,len(lo),(5000,len(lo)))].mean(1)-hi[rng.integers(0,len(hi),(5000,len(hi)))].mean(1)
F={k:sum(z['false_alarms']['learned',k] for z in H if z['R2']>=.3) for k in('uniform','peak')}; L.append(f"US second_test: difference between low and high R2 groups at 6 h {lo.mean()-hi.mean():.1f} [{np.quantile(b,.025):.1f}, {np.quantile(b,.975):.1f}], groups {len(lo)} and {len(hi)}; false alarms in the high group {F['peak']} against {F['uniform']}, ratio {F['peak']/F['uniform']:.2f}")
open('out/confirmatory.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
