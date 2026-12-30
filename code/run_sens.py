import sys; sys.path.insert(0,'/home/claude/srw/code')
from exp_on import *
import subprocess
t=time.time(); LG=INS[9:]; jobs=[]
# response time and offline-to-online transfer
for ton in (.05,.1,.25,1.0): jobs+=[J(i,'medium',r,'ER',al,f'{al}_ton{ton}',ton=ton) for i in LG for r in range(REPS) for al in ('RL','RLC','RW')]
# stability weight
jobs+=[J(i,'medium',r,'ER','RL',f'om{w}',omega=w) for i in LG for r in range(REPS) for w in (0,.05,.2,.4)]
# trigger threshold
jobs+=[J(i,'medium',r,'SER','RL',f'kap{k}',kap=k) for i in LG for r in range(REPS) for k in (0,.03,.1)]
# one event type at a time
jobs+=[J(i,ty,r,p,'RL',f'{p}') for i in INS for ty in ('brk','ord','dly') for r in range(REPS) for p in ('RS','ER')]
run(jobs,R+'res/sens.csv',chunk=4); print('sens',time.time()-t)
# tightness of the sustainability limits (coefficient beta of the threshold rule) and recovery reserve
TI=['LP10','LP11','LP12','LP13','LP14','LP15','LP16','LP17']; bj=[];jj=[]
for i in TI:
    I=read(f'{R}inst/{i}.txt'); M=I['M']; L=open(f'{R}inst/{i}.txt').read().rstrip('\n').split('\n')
    for b in (.8,.6,.4):
        f=lambda a:M*a.min()+b*M*(a.max()-a.min()); n=f'{i}b{b}'; LL=L[:-3]+[f"{f(I['cost'])} {f(I['en'])} {I['rho']}"]+L[-2:]; open(f'{R}inst/{n}.txt','w').write('\n'.join(LL)+'\n')
        bj.append(f"job=on id={n} inst={R}inst/{n}.txt ev={R}ev/none.ev pol=RS alg=RL tl={.1*I['N']} seed=100 saveb={R}ev/{n}.base saveq={R}ev/{n}.q")
        for r in range(REPS):
            for p,rh in (('RS',0),('ER',0),('ER',.25),('ER',.5)): jj.append(f'job=on id={n}|medium|{r}|{p}{rh} inst={R}inst/{n}.txt ev={R}ev/{i}_medium_{r}.ev base={R}ev/{n}.base qt={R}ev/{n}.q pol={p} alg=RL ton=.5 seed={r+1} resv={rh} ot0=0.001 oq=0.12')
run(bj,R+'res/baseb.csv',chunk=1); run(jj,R+'res/tight.csv',chunk=4); print('tight',time.time()-t)
run([J(i,s,r,'ER','RL','cmp',ton=.05,cmp=CMP) for i in INS for s in LEVEL for r in (4,5)],R+'res/epoch05.csv',chunk=2); print('epoch05',time.time()-t)
