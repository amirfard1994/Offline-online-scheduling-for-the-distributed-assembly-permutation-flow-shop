from figstyle import *; from an_sens import sens; import numpy as np
a=sens(); a['ins']=a.inst
def ms(m,c='red'):
    x=a[a.meth==m]; k=x.groupby('ins')[c].mean().values; r=np.random.default_rng(0); b=[r.choice(k,len(k)).mean() for _ in range(3000)]; return x[c].mean(),np.percentile(b,2.5),np.percentile(b,97.5)
fig,ax=plt.subplots(1,3,figsize=(5.9,2.35),width_ratios=[1.15,1,1])
T=['0.05','0.1','0.25','0.5','1.0']
for j,(q,n) in enumerate((('RL','RL-ALNS'),('RLC','RL-ALNS (no transfer)'),('RW','RW-ALNS'))):
    v=np.array([ms('base' if (q=='RL' and t=='0.5') else f'{q}_ton{t}') for t in T]); x=np.arange(5)+(j-1)*.17
    ax[0].errorbar(x,v[:,0],yerr=[v[:,0]-v[:,1],v[:,2]-v[:,0]],color=COL[q],marker='osD'[j],ms=3.2,lw=1,elinewidth=.7,capsize=1.5,label=n)
ax[0].set_xticks(range(5)); ax[0].set_xticklabels(['0.05','0.1','0.25','0.5','1']); ax[0].set_xlabel('Response time $\\ell^{on}$ (s)'); ax[0].set_ylabel('Makespan reduction vs. RS (%)'); ax[0].legend(loc='upper left',fontsize=6.3,ncol=1); 
def dual(ax,ms_,lab,c2,yl2,xl):
    v=np.array([ms(m) for m in ms_]); x=np.arange(len(ms_)); ax.bar(x,v[:,0],yerr=[v[:,0]-v[:,1],v[:,2]-v[:,0]],color='#9EC9E8',width=.6,error_kw=dict(lw=.7,capsize=1.5)); ax.set_xticks(x); ax.set_xticklabels(lab); ax.set_xlabel(xl)
    b=ax.twinx(); y=[a[a.meth==m][c2].mean() for m in ms_]; b.plot(x,y,color='#D55E00',marker='o',ms=3.2,lw=1.1); b.set_ylabel(yl2,color='#D55E00'); b.spines['right'].set_visible(True); b.spines['right'].set_color('#D55E00'); b.tick_params(axis='y',colors='#D55E00'); b.set_ylim(0,max(y)*1.18); print(xl,np.round(y,1),v.round(2)[:,0])
    return b
dual(ax[1],['om0','om0.05','base','om0.2','om0.4'],['0','0.05','0.1','0.2','0.4'],'mv','Components moved','Stability weight $\\omega$'); dual(ax[2],['base','kap0','kap0.01','kap0.03','kap0.1'],['ER','0','0.01','0.03','0.1'],'nres','Optimizations','Trigger threshold $\\kappa$')
for z in ax[1:]: z.set_ylim(0,5)
ax[0].set_ylim(0,6.6)
for z,t in zip(ax,'abc'): z.set_title(f'({t})',fontsize=8,loc='left')
fig.tight_layout(w_pad=.8); fig.savefig(FIG+'sensitivity.pdf'); fig.savefig('/tmp/sens.png',dpi=170)
