import subprocess,random
from gen import *; from check import check
import os; os.makedirs('/tmp/t',exist_ok=True)
J=[];n=0
out=subprocess.run('./srdap',input='\n'.join(f'job=off id={i} inst=../inst/{i}.txt alg={a} tl=0.3 seed=3 full=1' for i in ['SP4','SP9','LP11','LP18'] for a in ['RL','RW','UN','IG','VNS','SA']),capture_output=True,text=True).stdout
for l in out.splitlines():
    x=l.split(','); b,H=pfs(read(f'../inst/{x[0]}.txt'),x[9]); assert abs(b-float(x[4]))<1e-6,(l,b); assert float(x[5])<=b+1e-9
print('offline checks ok',len(out.splitlines()))
jobs=[];meta=[]
for i in ['SP1','SP4','SP8','LP10','LP14','LP18']:
    I=read(f'../inst/{i}.txt')
    for lev in LEVEL:
        for sd in range(4):
            e=f'/tmp/t/{i}_{lev}_{sd}.ev'; events(I,60,lev,sd,e)
            for pol,al in [('RS','RL'),('ER','RL'),('ER','IG'),('ER','SA'),('SER','RW')]+([('CR','RL')] if i[0]=='S' else []):
                k=len(jobs); jobs.append(f'job=on id={i}_{lev}_{sd} inst=../inst/{i}.txt ev={e} pol={pol} alg={al} tl=0.1 ton=0.02 seed=1 log=/tmp/t/{k}.log'); meta.append((f'../inst/{i}.txt',e,f'/tmp/t/{k}.log'))
out=subprocess.run('./srdap',input='\n'.join(jobs),capture_output=True,text=True); L=out.stdout.splitlines(); print(out.stderr[-500:],len(L),len(jobs))
for l,m in zip(L,meta): c=check(*m); assert abs(c-float(l.split(',')[5]))<1e-5
print('online checks ok',len(L)); print('\n'.join(L[-12:]))
