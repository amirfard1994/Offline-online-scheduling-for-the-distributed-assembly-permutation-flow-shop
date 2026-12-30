from figstyle import *; from case import an,bn,cn
from matplotlib.patches import Patch
import collections
PC=['#0072B2','#E69F00','#009E73','#CC79A7']; nm=['A','B','C','D (new order)']; site=['Winnipeg','Crookston','Wausaukee','Anniston']; prod=[0]*8+[1]*10+[2]*8+[3]*8
def rd(p):
    ops={};ship=[];asm=[];ev=[];cut=[]
    for l in open(f'/tmp/case_{p}.log'):
        x=l.split()
        if x[0]=='O': ops[int(x[2]),int(x[3])]=(int(x[1]),float(x[4]),float(x[5]))
        if x[0]=='X': ops.pop((int(x[2]),int(x[3])),None)
        if x[0]=='I': cut.append((int(x[1]),int(x[3]),float(x[4]),float(x[5])))
        if x[0]=='S': ship.append([int(x[1]),float(x[2]),float(x[3])])
        if x[0]=='A': asm.append((int(x[1]),float(x[2]),float(x[3])))
        if x[0]=='E': ev.append((int(x[1]),float(x[2]),float(x[5])))
    return ops,ship,asm,ev,cut
fig,axs=plt.subplots(2,1,figsize=(5.9,5.7),sharex=True)
for ax,p,t in zip(axs,('RS','ER'),('(a) Right shift','(b) Event-driven rescheduling with RL-ALNS')):
    ops,ship,asm,ev,cut=rd(p); yt=[];yl=[]
    y=lambda f,m:-(f*5.2+m)
    for (n,m),(f,s,e) in ops.items(): ax.barh(y(f,m),e-s,left=s,height=.82,color=PC[prod[n]],ec='white',lw=.4)
    for f in range(4):
        for m in range(4): yt.append(y(f,m)); yl.append(f'M{m+1}')
        ax.text(-7.2,y(f,1.5),site[f],rotation=90,va='center',ha='center',fontsize=7)
    f,m,s,e=cut[0]; ax.barh(y(f,m),e-s,left=s,height=.82,color='white',ec='#444',lw=.6,hatch='////')
    ax.barh(y(0,1),6,left=4,height=.82,color='#444444')
    for f,d,a in ship: ax.annotate('',xy=(a,y(4,.2)),xytext=(d,y(f,3)),arrowprops=dict(arrowstyle='-|>',lw=.7,color='#777777',ls='--',mutation_scale=7))
    ya=y(4,.8); yt.append(ya); yl.append('Assembly')
    for s,a,b in asm: ax.barh(ya,b-a,left=a,height=1.1,color=PC[s],ec='white',lw=.4); ax.text((a+b)/2,ya,'ABCD'[s],ha='center',va='center',color='white' if s!=1 else 'black',fontsize=7)
    C=max(b for _,_,b in asm); ax.axvline(C,color='k',lw=.7,ls=':'); ax.text(C+.5,y(3,2),f'{C:.1f} h',fontsize=7,va='center')
    for k,(ty,tt,_) in enumerate(ev): ax.axvline(tt,color='#D55E00',lw=.8); ax.text(tt+.25,1.0,'①②③'[k] if False else f'{k+1}',color='#D55E00',fontsize=7,va='bottom')
    ax.set_yticks(yt); ax.set_yticklabels(yl,fontsize=6); ax.set_ylim(ya-1,1.0); ax.set_xlim(0,91); ax.set_title(t,fontsize=8,loc='left',pad=11); ax.tick_params(axis='y',length=0)
axs[1].set_xlabel('Time (h)')
h=[Patch(color=c,label='Product '+n) for c,n in zip(PC,nm)]+[Patch(color='#444444',label='Repair'),Patch(fc='white',ec='#444',hatch='////',label='Interrupted operation')]
fig.legend(handles=h,loc='lower center',ncol=6,fontsize=7); fig.tight_layout(rect=(0,.035,1,1)); fig.savefig(FIG+'case.pdf'); fig.savefig('/tmp/case.png',dpi=170)
