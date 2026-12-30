import sys; sys.path.insert(0,'.')
from exp_on import *; import exp_on, an_ep, pandas as pd
TI=['T1','T2','T3']; N={'T1':90,'T2':160,'T3':200}
import shutil
for i in TI: shutil.copy(f'{R}tune/{i}.txt',f'{R}inst/{i}.txt')
run([f'job=on id={i} inst={R}inst/{i}.txt ev={R}ev/none.ev pol=RS alg=RL tl={.05*N[i]} seed=100 saveb={R}ev/{i}.base saveq={R}ev/{i}.q' for i in TI],R+'res/baset.csv',chunk=1)
for a,i in enumerate(TI):
    I,c,H=base_h(i)
    for r in range(3): events(I,H,'medium',900000+100*a+r,f'{R}ev/{i}_medium_{r}.ev')
cf=[f'UN_{t}_{q}' for t in ('0.001','0.003','0.01','0.02') for q in ('0.03','0.06','0.12')]+[f'IG_{t}' for t in ('0.0003','0.001','0.003','0.01')]+[f'SA_{t}' for t in ('0.0003','0.001','0.003')]
run([J(i,'medium',r,'ER','RL','cmp',ton=.5,cmp='/'.join(cf)) for i in TI for r in range(3)],R+'res/tune_on.csv',chunk=1)
