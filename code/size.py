import sys; sys.path.insert(0,'.')
from exp_on import *
import subprocess,pandas as pd
make()
jobs=[J(i,s,r,'RS','RL') for i in INS for s in LEVEL for r in range(REPS)]+[J(i,s,r,'CR','RL',ton=0.002) for i in INS for s in ['medium'] for r in range(2)]
p=subprocess.run('./srdap',input='\n'.join(jobs),capture_output=True,text=True); out=p.stdout.split(); print(p.stderr[-300:])
d=pd.DataFrame([x.split(',') for x in out]); d[['i','s','r','m']]=d[0].str.split('|',expand=True,regex=False)
for c in (4,5,6,7,8,9,10): d[c]=d[c].astype(float)
d['deg']=100*(d[5]/d[4]-1); print(d.groupby(['m','s'])[[6,7,8,9,10,'deg']].mean().round(2)); print(d.groupby(['m','s'])[[6,10]].sum())
