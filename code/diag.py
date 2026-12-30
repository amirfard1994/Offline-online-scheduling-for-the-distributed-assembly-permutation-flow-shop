import sys,pandas as pd,time
from runner import run
R='/home/claude/srw/'; N={'T1':90,'T2':160,'T3':200}
def go(cfgs,out,seeds,f=0.02):
    jobs=[f"job=off id={c}|{i} inst={R}tune/{i}.txt tl={f*N[i]} seed={s} {a}" for c,a in cfgs.items() for i in N for s in seeds]
    t=time.time(); run(jobs,R+'res/'+out); d=pd.read_csv(R+'res/'+out,header=None,names='id alg seed c0 c lb t it tb'.split()); d[['cfg','inst']]=d.id.str.split('|',expand=True)
    ref={'T1':None}; m=d.groupby(['cfg','inst']).c.mean().unstack(); b=pd.read_csv(R+'res/best_tune.csv',index_col=0).iloc[:,0] if False else m.min(); m['rpd']=(100*(m/m.min()-1)).mean(axis=1); print(m.round(2).sort_values('rpd').to_string()); print(len(jobs),round(time.time()-t)); return d
