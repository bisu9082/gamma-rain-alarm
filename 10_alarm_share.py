"""How the rain-specific rule changes when wet hours receive 10, 25, 50 or 75% of the false alarms -> out/alarm_share.csv, figures/fig5"""
import importlib,os,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}; SH=('time',.1,.25,.5,.75); C={f'c{h}':[1.]*h for h in(1,3,6,24)}; SZ=(.5,.75,1.,1.25); O={}
def go(w,n,x,P,cut):
    for s in SH: A.OPT['wet_share']=None if s=='time' else s; O[s,w,n]=A.station(x,P,cut,C,SZ,('learned',))
for (w,n),z in S.items():
    if w=='US': x,P,_=A.us(n); go(w,n,x,P,z['cut'])
for n,x,P in A.finland():
    if ('FI',n) in S: go('FI',n,x,P,'2023-01-01')
bad=sum((O['time',*k]['miss'][q]!=z['miss'][q]).any() for k,z in S.items() for q in O['time',*k]['miss']); print('main analysis reproduced, differing entries:',bad); assert bad==0
rng=np.random.default_rng(1); T=[]
for w in('US','FI'):
    N=[k for k in S if k[0]==w]; I=rng.integers(0,len(N),(5000,len(N)))
    for s in SH:
        Z=[O[s,*k] for k in N]; Y=sum(z['years'] for z in Z); fa=sum(z['false_alarms']['learned','separate'] for z in Z)/Y; tw,td=[np.median([z['thr']['learned','separate'][i]/z['thr']['learned','uniform'][0] for z in Z]) for i in(0,1)]
        for sn in('rain','dry'):
            for c in C:
                for f in SZ:
                    m=np.array([100*z['miss'][sn,'learned','separate',c,f].sum()/z['n'] for z in Z]); u=np.array([100*z['miss'][sn,'learned','uniform',c,f].sum()/z['n'] for z in Z]); b=m[I].mean(1); d=(m-u)[I].mean(1); T.append((w,s,sn,c,f,m.mean(),*np.quantile(b,[.025,.975]),u.mean(),(m-u).mean(),*np.quantile(d,[.025,.975]),fa,tw,td))
D=pd.DataFrame(T,columns='country wet_share start release size missed_pct lo hi uniform_pct diff diff_lo diff_hi false_alarms_per_year wet_threshold_ratio dry_threshold_ratio'.split()); D.round(3).to_csv('out/alarm_share.csv',index=False)
# ---- Figure 5
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'legend.fontsize':7.5,'pdf.fonttype':42})
COL=dict(rain='#1B4F8A',dry='#C98A00'); MK=dict(rain='o',dry='s'); f,ax=plt.subplots(2,2,figsize=(7.2,5.2),sharex=True,sharey=True,constrained_layout=True)
for a,l,(c,s,w) in zip(ax.flat,'abcd',(('c1',1.,'US'),('c1',1.,'FI'),('c6',.75,'US'),('c6',.75,'FI'))):
    a.axvspan(85,101,color='#f1f1f1',lw=0); a.grid(axis='y',color='#e3e3e3',lw=.6); a.set_axisbelow(True)
    for sn in('rain','dry'):
        q=D[(D.country==w)&(D.start==sn)&(D.release==c)&(D['size']==s)]; t=[100*np.mean([z['wet_share'] for k,z in S.items() if k[0]==w])]+[10,25,50,75]; col=COL[sn]
        a.errorbar(t,q.missed_pct,yerr=[q.missed_pct-q.lo,q.hi-q.missed_pct],color=col,marker=MK[sn],ms=4.6,lw=1.6,elinewidth=1); a.plot(t[0],q.missed_pct.iloc[0],MK[sn],ms=8.5,mfc='none',mec=col,mew=1.1); a.plot(93,q.uniform_pct.iloc[0],MK[sn],ms=5.5,mfc='white',mec=col,mew=1.4)
    a.set_title({'US':'United States','FI':'Finland'}[w]+', '+{'c1':'1 h release at the limit','c6':'6 h release at 0.75 times the limit'}[c],fontsize=8,loc='left'); a.text(-.03,1.04,l,transform=a.transAxes,fontweight='bold',fontsize=10,ha='right')
    a.set_xlim(0,101); a.set_ylim(-3,100); a.set_xticks([10,25,50,75,93],['10','25','50','75','uniform\nrule']); a.set_xticks([t[0]],minor=True); a.tick_params(axis='x',which='minor',length=3)
f.supxlabel('Share of the false alarms given to wet hours (%)',fontsize=8); f.supylabel('Missed releases (%)',fontsize=8)
f.legend(handles=[Line2D([],[],color=COL['rain'],marker='o',ms=4.6,lw=1.6,label='starts in rain'),Line2D([],[],color=COL['dry'],marker='s',ms=4.6,lw=1.6,label='starts in dry weather'),Line2D([],[],marker='o',lw=0,ms=8.5,mfc='none',mec='#333333',label='outlined: division by time (main analysis)'),Line2D([],[],marker='o',lw=0,ms=5.5,mfc='white',mec='#333333',mew=1.4,label='uniform rule')],loc='outside upper center',ncol=4)
f.savefig('figures/fig5.pdf'); f.savefig('figures/fig5.png',dpi=300)
