from figstyle import *; from an_off import d; import numpy as np
fig,axs=plt.subplots(1,3,figsize=(5.9,2.2)); NM=dict(RL='RL-ALNS',RW='RW-ALNS',UN='UN-ALNS',IG='IG',VNS='VNS',SA='SA'); LS=dict(RL='-',RW='--',UN=':',IG='-',VNS='-',SA='-')
for ax,i,T in zip(axs,('LP12','LP15','LP18'),(4.5,8,10)):
    g=np.geomspace(.02,T,120)
    for a in ('VNS','SA','IG','UN','RW','RL'):
        Y=[]
        for _,r in d[(d.id==i)&(d.alg==a)].iterrows():
            tr=[tuple(map(float,x.split(':'))) for x in str(r.trace).split(';') if ':' in x]; t=np.array([0]+[x[0] for x in tr]); c=np.array([r.c0]+[x[1] for x in tr]); Y.append(c[np.searchsorted(t,g,side='right')-1])
        ax.plot(g,np.mean(Y,0),color=COL[a],ls=LS[a],label=NM[a],lw=1.6 if a=='RL' else 1.1)
    ax.set_xscale('log'); ax.set_title(i,fontsize=8); ax.set_xlabel('CPU time (s)')
axs[0].set_ylabel('Mean best makespan (h)'); h,l=axs[0].get_legend_handles_labels(); fig.legend(h[::-1],l[::-1],loc='lower center',ncol=6); fig.tight_layout(rect=(0,.08,1,1)); fig.savefig(FIG+'convergence.pdf'); fig.savefig('/tmp/conv.png',dpi=170)
# operator usage
RN=['R1 random','R2 critical','R3 worst','R4 scattered','R5 block','R6 mode']; IN=['I1 greedy','I2 regret','I3 perturbed','I4 consolid.']
fig,axs=plt.subplots(1,2,figsize=(4.3,2.5),sharey=True)
for ax,p,t in zip(axs,('SP','LP'),('Small','Large')):
    q=d[(d.alg=='RL')&d.id.str.startswith(p)].ops.str.split(';').apply(lambda x:np.array(x[:24],float)); U=np.mean([100*x/x.sum() for x in q],0).reshape(6,4); print(t,U.round(1),U.sum(1).round(1),U.sum(0).round(1))
    im=ax.imshow(U,cmap='Blues',vmin=0,vmax=9,aspect='auto'); ax.set_xticks(range(4)); ax.set_xticklabels(IN,rotation=40,ha='right',fontsize=7); ax.set_yticks(range(6)); ax.set_yticklabels(RN,fontsize=7); ax.set_title(t,fontsize=8); ax.tick_params(length=0)
    for a in range(6):
        for b in range(4): ax.text(b,a,f'{U[a,b]:.1f}',ha='center',va='center',fontsize=6.6,color='white' if U[a,b]>5.5 else 'black')
    for s in ax.spines.values(): s.set_visible(False)
fig.tight_layout(); fig.savefig(FIG+'operators.pdf'); fig.savefig('/tmp/ops.png',dpi=220)
