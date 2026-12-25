"""Detection probability against false-alarm rate for releases of fixed size -> out/operating_curves.csv, figures/fig6"""
import importlib,pickle
import numpy as np,pandas as pd
A=importlib.import_module('3_analyse'); R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}
TG=(2,4,6,12,24,48); C={'c1':[1.],'c6':[1.]*6}; SIZE=(0.,.75,1.); O={}; MDI=A.detection_limit
RUN=[('uniform','uniform',None),('separate','separate',None),('separate50','separate',.5),('peak','peak',None)]
def go(k,x,P,cut):
    A.detection_limit=lambda *a:S[k]['mdi']          # size fixed at the limit of the main analysis
    for t in TG:
        for sh in(None,.5): A.OPT.update(target=t,wet_share=sh); O[k,t,sh]=A.station(x,P,cut,C,SIZE,('learned',))
for k,z in S.items():
    if k[0]=='US': x,P,_=A.us(k[1]); go(k,x,P,z['cut'])
for n,x,P in A.finland():
    if ('FI',n) in S: go(('FI',n),x,P,'2023-01-01')
bad=sum((O[k,12,None]['miss'][q]!=S[k]['miss'][q]).any() for k in S for q in O[k,12,None]['miss'] if q[4]>0); print('main analysis reproduced, differing entries:',bad); assert bad==0
rng=np.random.default_rng(1); T=[]
for w in('US','FI'):
    N=[k for k in S if k[0]==w]; I=rng.integers(0,len(N),(5000,len(N)))
    for name,rule,sh in RUN:
        for t in TG:
            Z=[O[k,t,sh] for k in N]; fa=np.array([sum(z['false_alarms']['learned',rule] for z in Z)/sum(z['years'] for z in Z)])  # pooled over stations, as in the text and Table S3
            for sn in('rain','dry'):
                for c,f in(('c1',1.),('c6',.75)):
                    p=lambda f:np.array([100*(1-z['miss'][sn,'learned',rule,c,f].sum()/z['weeks'][sn].sum()) for z in Z]); d=p(f); T.append((w,name,t,sn,c,f,fa.mean(),d.mean(),*np.quantile(d[I].mean(1),[.025,.975]),p(0.).mean()))
D=pd.DataFrame(T,columns='country rule target_per_year start release size false_alarms_per_year detected_pct lo hi alarm_without_release_pct'.split()); D.round(3).to_csv('out/operating_curves.csv',index=False)
# ---- figure
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'legend.fontsize':7.5,'pdf.fonttype':42})
ST=dict(uniform=('#0072B2','o','-','uniform'),separate=('#D55E00','s','-','rain-specific, division by time'),separate50=('#CC79A7','D','-','rain-specific, half of the alarms in wet hours'),peak=('#009E73','^','--','rain-based correction'))
f,ax=plt.subplots(2,2,figsize=(7.2,4.5),sharex=True,sharey=True,constrained_layout=True)
for a,l,(sn,w) in zip(ax.flat,'abcd',(('rain','US'),('rain','FI'),('dry','US'),('dry','FI'))):
    a.grid(color='#e6e6e6',lw=.6); a.set_axisbelow(True)
    for k,(c,m,ls,_) in ST.items():
        q=D[(D.country==w)&(D.start==sn)&(D.release=='c1')&(D.rule==k)]; x=q.false_alarms_per_year
        a.errorbar(x,q.detected_pct,yerr=[q.detected_pct-q.lo,q.hi-q.detected_pct],color=c,marker=m,ms=4.2,lw=1.5,ls=ls,elinewidth=.9); e=q[q.target_per_year==12]; a.plot(e.false_alarms_per_year,e.detected_pct,m,ms=8,mfc='none',mec=c,mew=1)
        if k=='uniform': a.plot(x,q.alarm_without_release_pct,':',color='#0072B2',lw=1.2)
    a.set_xscale('log'); a.set_xlim(2.5,60); a.set_xticks([3,5,10,20,50],['3','5','10','20','50']); a.minorticks_off(); a.set_ylim(-4,107)
    a.set_title(f"{'Start in rain' if sn=='rain' else 'Start in dry weather'}, {'United States' if w=='US' else 'Finland'}",fontsize=8,loc='left'); a.text(-.03,1.04,l,transform=a.transAxes,fontweight='bold',fontsize=10,ha='right')
f.supxlabel('False alarms per year in the test period',fontsize=8); f.supylabel('Detected releases (%)',fontsize=8)
f.legend(handles=[Line2D([],[],color=c,marker=m,ls=ls,ms=4.2,lw=1.5,label=t) for c,m,ls,t in ST.values()]+[Line2D([],[],marker='o',lw=0,ms=8,mfc='none',mec='#333333',label='outlined: 12 per year in learning'),Line2D([],[],color='#0072B2',ls=':',lw=1.2,label='uniform, no release added')],loc='outside upper center',ncol=3)
f.savefig('figures/fig6.pdf'); f.savefig('figures/fig6.png',dpi=200)
print(D[(D.release=='c1')].pivot_table(index=['country','start','target_per_year'],columns='rule',values=['detected_pct','alarm_without_release_pct']).round(1).to_string())
