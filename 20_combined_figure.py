"""Figure 8: the combined rule beside the other rules, from out/combined_rule.csv and out/combined_us2026.csv -> figures/fig8 (run after 19)"""
import numpy as np,pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D; from matplotlib.patches import Patch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'legend.fontsize':7.5,'pdf.fonttype':42})
D=pd.concat([pd.read_csv('out/combined_rule.csv',dtype={'period':str}),pd.read_csv('out/combined_us2026.csv',dtype={'period':str})])
SC=[('rain','c1',1.,'1 h, 1 ×\nin rain'),('rain','c6',.75,'6 h, 0.75 ×\nin rain'),('dry','c1',1.,'1 h, 1 ×\ndry'),('dry','c1',.5,'1 h, 0.5 ×\ndry')]
RU=[('uniform','#0072B2','uniform'),('rain-specific','#D55E00','rain-specific, division by time'),('rain-specific, half','#CC79A7','rain-specific, half of the alarms in wet hours'),('correction','#009E73','rain-based correction'),('combined','#222222','combined')]
DS=[('FI','2026','Finland 2026, test as planned'),('US','2026','United States 2026, test with two deviations')]; letter=lambda a,l,x=-.03:a.text(x,1.04,l,transform=a.transAxes,fontweight='bold',fontsize=10,ha='right'); ALL=DS+[('FI','2023-2025',''),('US','2023-2025','')]
def get(w,p,r,s):
    q=D[(D.country==w)&(D.period==p)&(D.rule==r)&(D.start==s[0])&(D.release==s[1])&(D['size']==s[2])]; assert len(q)==1; return q.iloc[0]
f=plt.figure(figsize=(7.2,5.9),constrained_layout=True); gs=f.add_gridspec(2,2); AX=[f.add_subplot(gs[0,0]),f.add_subplot(gs[0,1])]; AD=f.add_subplot(gs[1,:]); x=np.array([0,1,2.2,3.2]); bw=.15
for a,(w,p,t),_l in zip(AX,DS,'ab'):
    letter(a,_l)
    a.grid(axis='y',color='#e6e6e6',lw=.6); a.set_axisbelow(True)
    for i,(r,c,_) in enumerate(RU):
        v=np.array([get(w,p,r,s).missed_pct for s in SC]); a.bar(x+(i-2)*bw,np.maximum(v,.6),bw*.86,color=c,lw=0)
        if r=='combined':
            for xx,vv in zip(x,v): a.text(xx+2.62*bw,vv,f'{vv:.0f}',ha='left',va='center' if vv>3 else 'bottom',fontsize=7,color='#222222')
    a.set_xticks(x,[s[3] for s in SC]); a.set_xlim(-.5,3.82); a.set_ylim(0,108); a.set_yticks(range(0,101,25)); a.set_title(t,loc='left',fontsize=8); a.tick_params(axis='x',length=0); a.axvline(1.66,color='#bbbbbb',lw=.6,ls=(0,(3,3)))
AX[0].set_ylabel('Releases missed (%)')
a=AD; a.grid(axis='y',color='#e6e6e6',lw=.6); a.set_axisbelow(True); a.axhline(0,color='#555555',lw=.7); a.plot([-.5,.5],[10,10],color='#D55E00',lw=1,ls='--'); a.text(.55,10,'margin of the tests (+10)',fontsize=7,color='#D55E00',va='center',ha='left')
MK=[('o','#222222','Finland 2026 (test as planned)'),('s','#222222','United States 2026 (test with two deviations)'),('o','white','Finland 2023–2025 (estimate)'),('s','white','United States 2023–2025 (estimate)')]
for j,((w,p,_),(m,fc,_l)) in enumerate(zip(ALL,MK)):
    q=[get(w,p,'combined',s) for s in SC]; d=np.array([z['diff'] for z in q]); lo=np.array([z.lo for z in q]); hi=np.array([z.hi for z in q]); xx=x+(j-1.5)*.17
    a.errorbar(xx,d,yerr=[d-lo,hi-d],fmt='none',ecolor='#222222',elinewidth=.9); a.plot(xx,d,m,ms=5,mfc=fc,mec='#222222',mew=1.1,lw=0)
a.set_xticks(x,[s[3].replace('\n',', ') for s in SC]); a.tick_params(axis='x',length=0); a.set_ylabel('Combined minus uniform (points)'); a.set_title('Difference from the uniform rule, with 95% intervals',loc='left',fontsize=8); letter(a,'c',-.012); a.set_ylim(-90,22); a.set_xlim(-.6,3.8); a.axvline(1.6,color='#bbbbbb',lw=.6,ls=(0,(3,3)))
a.legend(handles=[Line2D([],[],marker=m,lw=0,ms=5,mfc=fc,mec='#222222',mew=1.1,label=l) for m,fc,l in MK],loc='lower left',fontsize=7,handletextpad=.3,borderaxespad=.3,ncol=2,columnspacing=1.2)
f.legend(handles=[Patch(color=c,label=l) for _,c,l in RU],loc='outside upper center',ncol=3,handlelength=1.2)
for e in('pdf','png'): f.savefig(f'figures/fig8.{e}',dpi=200)
