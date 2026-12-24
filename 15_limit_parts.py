"""Parts of the detection limit: measurement noise, other dry-weather variation, rain; and the part of the rain share that the correction recovers -> out/limit_parts.csv"""
import importlib,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); S={k:z for k,z in pickle.load(open('work/stations.pkl','rb')).items() if 'excluded' not in z}; T12=A.OPT['target']
def noise_factor(years=300,seed=0):   # detection limit of unit white noise under the same baseline, false-alarm rate and definition
    n=int(years*A.YEAR); x=pd.Series(np.random.default_rng(seed).normal(size=n)); z=A.residual(x).values; ok=np.isfinite(z); C=np.arange(1,6,.01)
    i=np.where(ok)[0]; v=z[i]; c=np.array([(lambda h:0 if not len(h) else 1+int((np.diff(h)>A.GAP).sum()))(i[v>u]) for u in C]); b=np.where(c>T12*ok.sum()/A.YEAR)[0]; u=C[b[-1]+1]; w=A.win(np.where(ok,z,np.nan),6).max(1); return u,float(np.nanquantile(u-w,.9))
U1,K1=noise_factor(); print('white noise: threshold %.2f and limit %.2f standard deviations'%(U1,K1)); T=[]
def lim(z,v,m,start,target,wet=None):   # wet given: exceedances in wet and dry hours counted apart, as in 3_analyse.thresholds
    n=A.episodes(z,v&m) if wet is None else A.episodes(z,v&m&wet)+A.episodes(z,v&m&~wet); u=A.GRID[A.lowest(n,target*(v&m).sum()/A.YEAR)]; return u,A.detection_limit(z,v,start,u)
def go(k,x,P):
    q=S[k]; p=P[0]; ix=x.index; tr=np.asarray((ix<q['cut'])&A.warm(ix)); r=A.residual(x); d12=(A.roll(p,12)==0).values; d3=(A.roll(p,3)==0).values; v,z=A.prepare(r,p,tr); allh=np.ones(len(ix),bool); wet=(A.roll(p,A.OPT['wet_hours'])>=A.OPT['wet_mm']-1e-6).values
    u,La=lim(z,v,allh,d12,T12,wet); uj,Lj=lim(z,v,allh,d12,T12); assert abs(La-q['mdi'])<1e-9,(k,La,q['mdi'])
    ud,Ld=lim(z,v,d12,d12,T12); ud3,Ld3=lim(z,v,d3,d12,T12)
    pk=q['slope']*A.response(P[q['lag']],q['exponent']); rk=A.residual(x-pk).where(r.notna()); vk,zk=A.prepare(rk,p,tr); uk,Lk=lim(zk,vk,allh,d12,T12,wet); assert uk==q['thr']['learned','peak'][0],k
    y=x.values; ok=v&d12; m=ok[2:]&ok[1:-1]&ok[:-2]; s2=np.sqrt(np.var((y[2:]-2*y[1:-1]+y[:-2])[m])/6); m=ok[1:]&ok[:-1]; s1=np.sqrt(np.var((y[1:]-y[:-1])[m])/2); sd=float(np.std(z[ok]))
    T.append(dict(country=k[0],station=k[1],R2=q['R2'],background=float(np.nanmedian(y[tr])),L_all=La,L_dry=Ld,L_noise=K1*s2,L_corr=Lk,noise_sd=s2,noise_sd_first_difference=s1,dry_sd=sd,L_dry_3h=Ld3,L_all_joint=Lj,threshold_all=u,threshold_dry=ud,share_dry_hours=float((v&d12).sum()/v.sum())))
for k,z in S.items():
    if k[0]=='US': x,P,_=A.us(k[1]); go(k,x,P)
for n,x,P in A.finland():
    if ('FI',n) in S: go(('FI',n),x,P)
D=pd.DataFrame(T); D['rain_part']=100*(1-D.L_dry/D.L_all); D['noise_part']=100*D.L_noise/D.L_all; D['other_part']=100-D.rain_part-D.noise_part; D['recovered']=np.where(D.L_all-D.L_dry>=.05*D.L_all,100*(D.L_all-D.L_corr)/(D.L_all-D.L_dry),np.nan); D['joint_change']=100*(D.L_all_joint/D.L_all-1); D['rain_part_joint']=100*(1-D.L_dry/D.L_all_joint); D['rain_part_3h']=100*(1-D.L_dry_3h/D.L_all); D['noise_part_first_difference']=100*K1*D.noise_sd_first_difference/D.L_all
D.round(4).to_csv('out/limit_parts.csv',index=False); rng=np.random.default_rng(1)
for w in('US','FI'):
    q=D[D.country==w]; print(w,len(q),'recovered defined at',q.recovered.notna().sum())
    for c in('background','L_all','L_dry','L_noise','L_corr','noise_sd','dry_sd','rain_part','noise_part','other_part','recovered','rain_part_3h','rain_part_joint','joint_change','noise_part_first_difference','share_dry_hours'):
        v=q[c].dropna().values; b=np.median(v[rng.integers(0,len(v),(5000,len(v)))],1); print(f'  {c:28s} median {np.median(v):7.2f} [{np.quantile(b,.025):.2f}, {np.quantile(b,.975):.2f}]  IQR {np.quantile(v,.25):.2f} to {np.quantile(v,.75):.2f}  range {v.min():.2f} to {v.max():.2f}')
    print('  rank correlation recovered and R2: %.2f'%q[['recovered','R2']].corr('spearman').iloc[0,1],'| rain part and R2: %.2f'%q[['rain_part','R2']].corr('spearman').iloc[0,1])
# ---- figure
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'legend.fontsize':7.5,'pdf.fonttype':42})
ST=dict(L_all=('#0072B2','o','uniform rule, all hours'),L_corr=('#009E73','^','rain-based correction, all hours'),L_dry=('#333333','s','uniform rule, hours without rain only'),L_noise=('#999999','_','measurement noise alone (upper estimate)')); COL=dict(US='#0072B2',FI='#E69F00')
f,ax=plt.subplots(1,3,figsize=(7.4,3.5),constrained_layout=True,gridspec_kw=dict(width_ratios=[1.75,1,1.05]))
for a,w,l,t in zip(ax,('US','FI'),'ab',('United States, 53 stations','Finland, 27 stations')):
    q=D[D.country==w].sort_values('L_all'); x=np.arange(len(q)); a.vlines(x,q.L_noise,q[['L_all','L_dry','L_corr']].max(axis=1),color='#dddddd',lw=1,zorder=1)
    for k,(c,m,_) in ST.items(): a.scatter(x,q[k],s=30 if m=='_' else 13,c=c,marker=m,lw=1.3 if m=='_' else 0,zorder=3)
    a.set_yscale('log'); a.set_ylim(2,130); a.set_yticks([2,5,10,20,50,100],['2','5','10','20','50','100']); a.minorticks_off(); a.set_xticks([]); a.set_xlabel('Stations, by detection limit'); a.set_title(t,fontsize=8,loc='left'); a.text(-.03,1.03,l,transform=a.transAxes,fontweight='bold',fontsize=10,ha='right')
ax[1].tick_params(labelleft=False); ax[0].set_ylabel('Detection limit (nSv h$^{-1}$)'); a=ax[2]; a.grid(color='#e6e6e6',lw=.6); a.set_axisbelow(True)
for w,m in(('US','o'),('FI','s')): q=D[D.country==w]; a.scatter(q.R2,q.recovered,s=16,c=COL[w],marker=m,lw=0,label={'US':'United States','FI':'Finland'}[w])
a.set_xlim(0,.65); a.set_ylim(0,100); a.set_xlabel('$R^2$ of the rain model\nin the learning period'); a.set_ylabel('Part of the rain share that the\ncorrection recovers (%)'); a.legend(loc='lower right',handletextpad=.1); a.text(-.03,1.03,'c',transform=a.transAxes,fontweight='bold',fontsize=10,ha='right')
f.legend(handles=[Line2D([],[],color=c,marker=m,lw=0,ms=7 if m=='_' else 4.5,mew=1.5 if m=='_' else 0,label=t) for c,m,t in ST.values()],loc='outside upper center',ncol=2)
f.savefig('figures/fig7.pdf'); f.savefig('figures/fig7.png',dpi=200)
