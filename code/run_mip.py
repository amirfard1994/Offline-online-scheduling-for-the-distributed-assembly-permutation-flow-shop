import sys,json,time,subprocess; sys.path.insert(0,'/home/claude/srw/code')
import concurrent.futures as cf, pandas as pd
from exp_on import *; from mip import solve,offline_state
def off(i):
    I=read(f'{R}inst/{i}.txt'); d=pd.read_csv(R+'res/offline.csv',header=None); ub=d[d[0]==i][4].min(); r=solve(I,offline_state(I),ub,1800); r.update(id=i,ub=ub); print(json.dumps(r),flush=True); return r
def on(a):
    i,st=a; I=read(f'{R}inst/{i}.txt'); r=solve(I,st,st['rsC']*1.02,600); r.update(id=i,tau=st['tau'],nfree=int(sum(st['free'])),Zrl=st['Z'],Zrs=st['rs'],Crl=st['C'],SDrl=st['SD'],npre=sum(map(len,st['pre']))); print(json.dumps(r),flush=True); return r
if __name__=='__main__':
    S=[]
    for i in INS[:6]:
        for r in range(6):
            subprocess.run([EXE:='/home/claude/srw/code/srdap'],input=J(i,'high',r,'ER','RL',dump=f'/tmp/{i}_{r}.js'),text=True,capture_output=True); S+=[(i,json.loads(l)) for l in open(f'/tmp/{i}_{r}.js')]
    S=[x for x in S if sum(x[1]['free'])>=4]; import random; random.Random(1).shuffle(S); by={}; 
    for x in S: by.setdefault(x[0],[]).append(x)
    S=[x for i in by for x in by[i][:8]]; print(len(S),flush=True)
    with cf.ProcessPoolExecutor(2) as ex: a=list(ex.map(on,S)); json.dump(a,open(R+'res/mip_on.json','w')); b=list(ex.map(off,INS[:9])); json.dump(b,open(R+'res/mip_off.json','w'))
