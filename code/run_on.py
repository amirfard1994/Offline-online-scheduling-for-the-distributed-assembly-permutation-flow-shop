import sys; sys.path.insert(0,'/home/claude/srw/code')
from exp_on import *
t=time.time()
jobs=[J(i,s,r,'RS','RL') for i in INS for s in LEVEL for r in range(REPS)]
for al in ('RL','RLC','RW','UN','IG','SA'): jobs+=[J(i,s,r,'ER',al) for i in INS for s in LEVEL for r in range(REPS)]
jobs+=[J(i,s,r,'SER','RL') for i in INS for s in LEVEL for r in range(REPS)]
jobs+=[J(i,'medium',r,'CR','RL') for i in INS for r in range(REPS)]
run(jobs,R+'res/online.csv',chunk=4); print('online',time.time()-t)
run([J(i,s,r,'ER','RL','cmp',cmp=CMP) for i in INS for s in LEVEL for r in (4,5)],R+'res/epoch.csv',chunk=2); print('epoch',time.time()-t)
