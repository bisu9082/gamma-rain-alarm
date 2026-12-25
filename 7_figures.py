"""Figures 1-4 and S1 from raw/, out/ and work/ -> figures/"""
import json,os,pickle
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib.lines import Line2D; from matplotlib.colors import TwoSlopeNorm,LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'pdf.fonttype':42}); os.makedirs('figures',exist_ok=True)
INK='#333333'; COL={'US':'#0072B2','FI':'#E69F00'}; NAME={'US':'United States, 53 stations','FI':'Finland, 27 stations'}; m=lambda v:str(v).replace('-','−')
R=pickle.load(open('work/stations.pkl','rb')); S={k:z for k,z in R.items() if 'excluded' not in z}; Z=json.load(open('work/shapes.json')); T=pd.read_csv('out/missed.csv').set_index(['country','start','thresholds','rule','release','size']).sort_index(); SUP=pd.read_csv('out/supplement.csv')
G={'g1':[c for c in Z if Z[c]['h_half']==1],'g2':[c for c in Z if 2<=Z[c]['h_half']<=5],'g3':[c for c in Z if Z[c]['h_half']>=29]}; SIZES=(.25,.5,.75,1.,1.25,1.5,2.)
def letter(a,l,y=1.04): a.text(-.03,y,l,transform=a.transAxes,fontweight='bold',fontsize=10,ha='right')
def save(f,n): f.savefig(f'figures/{n}.pdf'); f.savefig(f'figures/{n}.png',dpi=300); plt.close(f)
def interval(w,sn,k,L,f,B=5000):   # mean over the releases in L; same resampling as 4_tables.py
    K=[z for a,z in S.items() if a[0]==w]; D=[np.mean([z['miss'][sn,'learned',k,c,f]-z['miss'][sn,'learned','uniform',c,f] for c in L],0) for z in K]; d=np.array([v.sum()/z['n'] for v,z in zip(D,K)]); rng=np.random.default_rng(1); I=rng.integers(0,len(K),(B,len(K))); A=100*d[I].mean(1); W=[]
    for v,z in zip(D,K): N=z['weeks'][sn]; u=np.where(N>0)[0]; q=rng.multinomial(len(u),np.ones(len(u))/len(u),size=1000); W.append((q@v[u])/(q@N[u]))
    C=100*np.array(W)[I,rng.integers(0,1000,I.shape)].mean(1); return 100*d.mean(),min(np.quantile(A,.025),np.quantile(C,.025)),max(np.quantile(A,.975),np.quantile(C,.975))
# ---- Figure 1: one real rain event. Station: detection limit closest to the Finnish median. Event: among test-period alarms of the uniform rule in rain that the rain-specific rule does not raise, the one with the median peak
import importlib; M=importlib.import_module('3_analyse')
F={k[1]:z for k,z in S.items() if k[0]=='FI'}; med=np.median([z['mdi'] for z in F.values()]); n1=min(F,key=lambda n:abs(F[n]['mdi']-med)); z1=F[n1]; x,P=next((x,P) for n,x,P in M.finland() if n==n1)
ix=x.index; p=P[0]; r=M.residual(x); te=np.asarray((ix>=z1['cut'])&M.warm(ix)); V,Q1=M.prepare(r,p,te); wet=(M.roll(p,3)>=1-1e-6).values; U=z1['thr']['learned','uniform'][0]; W1,D1=z1['thr']['learned','separate']; ts=np.where(wet,W1,D1); hit=V&(Q1>U); i=np.where(hit)[0]; E=[]
for g in np.split(i,np.where(np.diff(i)>M.GAP)[0]+1):
    w=slice(g[0]-36,g[0]+60)
    if wet[g].all() and not (V&(Q1>ts))[w].any() and V[w].all() and hit[w].sum()==len(g): E.append((Q1[g].max(),g[0],len(g)))
E.sort(); pk1,i0,len1=E[(len(E)-1)//2]; w=np.arange(i0-36,i0+60); h=w-i0; m1=z1['mdi']; c=Q1[w]
ra=[j for j in w if wet[j] and not hit[j] and U<Q1[j]+m1<=W1]; dr=[j for j in w if not wet[j] and D1<Q1[j]+m1<=U and j-i0>=24]; jr=ra[len(ra)//2]; jd=dr[len(dr)//2]
ua=[g[0] for g in np.split(i,np.where(np.diff(i)>M.GAP)[0]+1)]; print('Fig 1: uniform alarms in test period',len(ua),'in rain',int(wet[ua].sum()),'|',n1,'limit',round(m1,1),'uniform',U,'wet',W1,'dry',D1,'events',len(E),'start',ix[i0],'peak',round(pk1,1),'hours above',len1,'rain mm',round(p.iloc[w].sum(),1),'release at',ix[jr],ix[jd],'eligible',len(ra),len(dr),'wet hours',int(wet[w].sum()),'dry',int((~wet[w]).sum()))
f,ax=plt.subplots(3,1,figsize=(7.4,5.6),sharex=True,constrained_layout=True,gridspec_kw=dict(height_ratios=[.7,1.2,1.9]))
d=np.diff(np.r_[0,wet[w].astype(int),0]); 
for a in ax: [a.axvspan(h[s]-.5,h[min(e,len(h))-1]+.5,color='#dcebf5',lw=0,zorder=0) for s,e in zip(np.where(d==1)[0],np.where(d==-1)[0])]
ax[0].bar(h,p.iloc[w],width=.85,color='#56B4E9'); ax[0].set_ylabel('Rain\n(mm h$^{-1}$)'); letter(ax[0],'a'); ax[0].text(h[np.where(wet[w])[0][0]]-1,ax[0].get_ylim()[1]*.86,'wet hours (shaded)',ha='right',fontsize=7.5,color=INK)
ax[1].plot(h,x.iloc[w],color=INK,lw=1.3,label='recorded dose rate'); ax[1].plot(h,(x-r).iloc[w],color='#999999',lw=1.2,ls=(0,(4,2)),label='baseline (median of 168 h)'); ax[1].set_ylabel('Dose rate\n(nSv h$^{-1}$)'); ax[1].legend(loc='upper right'); letter(ax[1],'b')
a=ax[2]; a.plot(h,c,color=INK,lw=1.2,zorder=3); a.axhline(U,color='#0072B2',lw=1.5); a.step(h,ts[w],where='mid',color='#D55E00',lw=1.5); k=hit[w]; a.plot(h[k],c[k],'o',ms=5,color='#0072B2',mec='white',mew=.5,zorder=4)
for j,t,o in((jr,'1',(0,7)),(jd,'2',(8,-12))): a.plot([j-i0]*2,[Q1[j],Q1[j]+m1],color='#009E73',lw=1.4,ls=(0,(2,1.5)),zorder=4); a.plot(j-i0,Q1[j]+m1,'D',ms=6,color='#009E73',mec='white',mew=.6,zorder=5); a.annotate(t,(j-i0,Q1[j]+m1),xytext=o,textcoords='offset points',ha='center',fontsize=8.5,fontweight='bold',color=INK)
a.set_ylim(-6,max(W1,pk1)*1.12); a.set_ylabel('Increase above baseline\n(nSv h$^{-1}$)'); a.set_xlabel('Hours from the false alarm'); a.set_xlim(-36.5,59.5); a.set_xticks(range(-36,61,12),[m(v) for v in range(-36,61,12)]); letter(a,'c')
f.legend(handles=[Line2D([],[],color='#0072B2',lw=1.8,label='uniform threshold'),Line2D([],[],color='#D55E00',lw=1.8,label='rain-specific threshold'),Line2D([],[],marker='o',lw=0,ms=5,color='#0072B2',label='false alarm, uniform rule only'),Line2D([],[],marker='D',lw=0,ms=6,color='#009E73',label='added 1 h release')],loc='outside lower center',ncol=4,fontsize=7.5); save(f,'fig1')
# ---- Figure 2: gain and loss by size, duration and weather at the start
rows=[(f'c{h}',f'Constant, {h} h',[f'c{h}']) for h in(1,3,6,12,24)]+[('g1','Observed, 1 h (3 shapes)',G['g1']),('g2','Observed, 2 to 5 h (5)',G['g2']),('g3','Observed, 29 h or more (3)',G['g3'])]
cm=LinearSegmentedColormap.from_list('d',['#0072B2','#8fc1de','#f4f4f4','#eeb9a0','#C4501B']); nm=TwoSlopeNorm(0,-92,92); f,ax=plt.subplots(2,2,figsize=(7.4,5.4),sharex=True,sharey=True,constrained_layout=True); Q=[]
for a,l,(sn,w,t) in zip(ax.flat,'abcd',(('rain','US','Start in rain, United States'),('rain','FI','Start in rain, Finland'),('dry','US','Start in dry weather, United States'),('dry','FI','Start in dry weather, Finland'))):
    for i,(c,_,L) in enumerate(rows):
        y=i+(.3 if i>4 else 0)
        for j,s in enumerate(SIZES):
            v,lo,hi=interval(w,sn,'separate',L,s); Q.append((w,sn,c,s,v,lo,hi)); a.add_patch(plt.Rectangle((j-.48,y-.46),.96,.92,fc=cm(nm(v)),ec='none')); a.text(j,y,m('%+.0f'%v) if round(v)!=0 else '0',ha='center',va='center',fontsize=6.8,color='white' if abs(v)>62 else '#222222',fontweight='bold' if lo>2 or hi<-2 else 'normal')
    a.set_xlim(-.55,6.55); a.set_ylim(7.85,-.55); a.set_title(t,fontsize=8,loc='left'); letter(a,l); a.tick_params(length=0); a.set_xticks(range(7),['0.25','0.5','0.75','1','1.25','1.5','2']); [s.set_visible(False) for s in a.spines.values()]
ax[0,0].set_yticks([i+(.3 if i>4 else 0) for i in range(8)],[r[1] for r in rows]); f.supxlabel('Size of the release (multiples of the detection limit)',fontsize=8)
cb=f.colorbar(plt.cm.ScalarMappable(norm=nm,cmap=cm),ax=ax,shrink=.6,pad=.015); cb.set_ticks([-90,-45,0,45,90],labels=['−90','−45','0','+45','+90']); cb.set_label('Missed releases, rain-specific minus uniform\n(percentage points)',fontsize=7); cb.outline.set_visible(False); save(f,'fig2')
pd.DataFrame(Q,columns='country start release size diff lo hi'.split()).round(3).to_csv('out/figure2.csv',index=False)
W=[]   # all release times together, if releases are unrelated to rain: wet and dry starts weighted by their share of time
for w in('US','FI'):
    for k in('separate','peak'):
        for c in [f'c{h}' for h in(1,3,6,12,24)]+list(Z):
            for s in SIZES: W.append((w,k,c,s,100*np.mean([sum(p*(z['miss'][sn,'learned',k,c,s]-z['miss'][sn,'learned','uniform',c,s]).sum()/z['n'] for sn,p in(('rain',z['wet_share']),('dry',1-z['wet_share']))) for a,z in S.items() if a[0]==w])))
pd.DataFrame(W,columns='country rule release size diff'.split()).round(3).to_csv('out/all_starts.csv',index=False)
# ---- Figure 3: observed shapes
order=sorted(Z,key=lambda c:Z[c]['h_half']); sc=lambda h:'#bcbddc' if h==1 else '#807dba' if h<=5 else '#3f007d'; f=plt.figure(figsize=(7.4,3.7),constrained_layout=True); gs=f.add_gridspec(1,3,width_ratios=[1.05,1,1]); a=f.add_subplot(gs[0])
for c in order: v=np.array(Z[c]['shape']); a.plot(np.arange(24)-v.argmax(),v,color=sc(Z[c]['h_half']),lw=1.4,alpha=.85)
a.axhline(.5,color=INK,lw=.8,ls=(0,(4,2))); a.set_xlim(-6,18); a.set_xticks([-6,0,6,12,18],['−6','0','6','12','18']); a.set_ylim(0,1.04); a.set_xlabel('Hours from the peak'); a.set_ylabel('Increase relative to its peak'); letter(a,'a')
a.legend(handles=[Line2D([],[],color=sc(h),lw=1.8,label=t) for h,t in((1,'1 h above half peak'),(3,'2 to 5 h'),(30,'29 h or more'))],loc='upper center',bbox_to_anchor=(.5,1.27),ncol=1); b0=None
for l,s,g in(('b',.75,gs[1]),('c',1.,gs[2])):
    b=f.add_subplot(g,sharey=b0); b0=b0 or b; b.axvline(0,color=INK,lw=.9); b.grid(axis='x',color='#e3e3e3',lw=.6); b.set_axisbelow(True)
    for i,c in enumerate(order):
        for w,d in(('US',-.17),('FI',.17)): q=T.loc[(w,'rain','learned','separate',c,s)]; b.plot([q.lo,q.hi],[i+d]*2,color=COL[w],lw=1.6); b.plot(q['diff'],i+d,'o',color=COL[w],ms=4.2,mec='white',mew=.5)
    b.set_xlim(-60,62); b.set_xticks([-50,-25,0,25,50],['−50','−25','0','25','50']); b.set_title(f'Peak {"at" if s==1 else "0.75 times"} the limit',fontsize=8,loc='left'); letter(b,l); b.set_xlabel('Rain-specific minus uniform\n(percentage points)'); b.tick_params(labelleft=l=='b')
b0.set_yticks(range(11),[f"{c}, {Z[c]['h_half']} h"+('+' if Z[c]['h_half']>=29 else '') for c in order]); b0.set_ylim(10.6,-.6)
b.legend(handles=[Line2D([],[],color=COL[w],marker='o',ms=4.2,lw=1.6,label=NAME[w]) for w in COL],loc='upper right',bbox_to_anchor=(1.02,1.27)); save(f,'fig3')
# ---- Figure 4: rain-based correction
f,ax=plt.subplots(1,3,figsize=(7.4,3.2),constrained_layout=True,gridspec_kw=dict(width_ratios=[1,1,1.05])); e=lambda z:100*(z['miss']['rain','learned','peak','c6',.75]-z['miss']['rain','learned','uniform','c6',.75]).sum()/z['n']
for a,l,w in((ax[0],'a','US'),(ax[1],'b','FI')):
    for g,mk,fc in(('first_test','o',COL[w]),('second_test','^','white')):
        K=[z for k,z in S.items() if k[0]==w and z['group']==g]
        if K: a.plot([z['R2'] for z in K],[e(z) for z in K],mk,ms=5,mfc=fc,mec=COL[w],mew=1,alpha=.9)
    a.axhline(0,color=INK,lw=.9); a.set_xlim(0,.65); a.set_ylim(-85,45); a.set_yticks([-75,-50,-25,0,25],['−75','−50','−25','0','25']); a.set_title({'US':'United States','FI':'Finland'}[w],fontsize=8,loc='left'); a.set_xlabel('$R^2$ of the rain model\nin the learning period'); letter(a,l)
ax[1].tick_params(labelleft=False); ax[0].set_ylabel('Missed 6 h releases,\ncorrection minus uniform (points)'); ax[0].legend(handles=[Line2D([],[],marker='o',lw=0,ms=5,color=COL['US'],label='first test'),Line2D([],[],marker='^',lw=0,ms=5,mfc='white',mec=COL['US'],label='second test')],loc='upper right',handletextpad=.1)
a=ax[2]; V=[(None,'Full'),('no decay','No decay'),('linear','Linear\nin rain'),('rain shifted 14 d','Rain shifted\n14 days')]; a.axvline(0,color=INK,lw=.9)
for i,(v,_) in enumerate(V):
    for w,d in(('US',-.18),('FI',.18)):
        y=[T.loc[(w,'rain','learned','peak',c,.75)]['diff'] if v is None else SUP[(SUP.run==v)&(SUP.country==w)&(SUP.start=='rain')&(SUP.rule=='peak')&(SUP.release==c)&(SUP['size']==.75)]['diff'].iloc[0] for c in Z]; a.plot(y,[i+d]*11,'o',ms=3.4,color=COL[w],alpha=.4,mec='none'); a.plot([np.mean(y)]*2,[i+d-.15,i+d+.15],color=COL[w],lw=2.6)
a.set_yticks(range(4),[v[1] for v in V]); a.set_ylim(3.5,-.5); a.set_xlim(-57,6); a.set_xticks([-50,-25,0],['−50','−25','0']); a.set_title('Observed shapes',fontsize=8,loc='left'); a.set_xlabel('Correction minus uniform\n(points)'); letter(a,'c'); a.legend(handles=[Line2D([],[],color=COL[w],marker='o',ms=4,lw=2,label={'US':'United States','FI':'Finland'}[w]) for w in COL],loc='lower left'); save(f,'fig4')
# ---- Figure S1: sensitivity (means)
V=[(None,'Main analysis'),('4 per year','4 false alarms per year'),('24 per year','24 false alarms per year'),('0.2 mm in 1 h','Rain: 0.2 mm in 1 h'),('0.2 mm in 3 h','Rain: 0.2 mm in 3 h'),('1 mm in 6 h','Rain: 1 mm in 6 h'),('seed 1','Other random seed'),('rounded to 1 nSv/h','Finland rounded to 1 nSv h$^{-1}$'),('10 min data','Finland, 10 min data')]
f,ax=plt.subplots(1,2,figsize=(7.2,3.4),sharey=True,constrained_layout=True)
for a,l,sn,t in((ax[0],'a','rain','Release starts in rain'),(ax[1],'b','dry','Release starts in dry weather')):
    a.grid(axis='x',color='#e3e3e3',lw=.6); a.set_axisbelow(True)
    for i,(v,_) in enumerate(V):
        for w,d in(('US',-.17),('FI',.17)):
            p=[]
            for k in('uniform','separate'):
                if v is None: p.append(T.loc[(w,sn,'learned',k,'c1',1.)].missed_pct)
                else: q=SUP[(SUP.run==v)&(SUP.country==w)&(SUP.start==sn)&(SUP.rule==k)&(SUP.release=='c1')&(SUP['size']==1)]; p+=list(q.missed_pct)
            if len(p)==2: a.plot(p,[i+d]*2,color=COL[w],lw=1.3); a.plot(p[0],i+d,'o',ms=5,mfc='white',mec=COL[w],mew=1.2); a.plot(p[1],i+d,'o',ms=5,color=COL[w])
    a.set_title(t,fontsize=8,loc='left'); a.set_xlim(-3,100); letter(a,l)
ax[0].set_yticks(range(len(V)),[v[1] for v in V]); ax[0].set_ylim(len(V)-.5,-.5); f.supxlabel('Missed 1 h releases at the detection limit (%)',fontsize=8)
f.legend(handles=[Line2D([],[],color=COL[w],lw=2,label=NAME[w]) for w in COL]+[Line2D([],[],marker='o',lw=0,ms=5,mfc='white',mec=INK,label='uniform'),Line2D([],[],marker='o',lw=0,ms=5,color=INK,label='rain-specific')],loc='outside upper center',ncol=4); save(f,'figS1')
