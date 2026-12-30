from figstyle import *; from an_tune import effects,LEV
E=effects(); LB=dict(theta='Temperature $\\theta$',zeta='Removal share $\\zeta$',mu='Learning rate $\\mu$',gamma='Discount $\\gamma$',eps='Exploration $\\varepsilon$')
fig,axs=plt.subplots(1,5,figsize=(5.65,1.75),sharey=True)
for ax,k in zip(axs,LB):
    ax.axhline(2.871,color='#999999',lw=.7,ls=':'); ax.plot(range(3),E[k]['m'],color='#0072B2',marker='o',ms=3.5); ax.set_xticks(range(3)); ax.set_xticklabels([f'{v:g}' for v in LEV[k]]); ax.set_xlim(-.35,2.35); ax.set_xlabel(LB[k])
axs[0].set_ylabel('Mean RPD (%)'); axs[0].set_ylim(1.5,4.5); fig.tight_layout(w_pad=.4); fig.savefig(FIG+'tuning.pdf'); fig.savefig('/tmp/tun.png',dpi=200)
