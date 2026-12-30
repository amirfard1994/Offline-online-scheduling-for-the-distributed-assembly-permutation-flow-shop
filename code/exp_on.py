import sys,time,json; sys.path.insert(0,'/home/claude/srw/code')
from runner import run; from gen import read,events,pfs,LEVEL
R='/home/claude/srw/'; INS=[f'SP{k}' for k in range(1,10)]+[f'LP{k}' for k in range(10,19)]
def base_h(i):
    I=read(f'{R}inst/{i}.txt'); L=open(f'{R}ev/{i}.base').read().split('\n'); s=[]
    for l in L[1:1+I['F']]: a=l.split(); s.append(a[0]+':'+' '.join(a[2:]))
    c,H=pfs(I,'|'.join(s)); return I,c,H
REPS=4
OP=dict(RL=(.001,.12),RLC=(.001,.12),RW=(.001,.12),UN=(.001,.12),IG=(.0003,.12),SA=(.0003,.12)) # online temperature factor and removal share
CMP='RLC_0.001_0.12/RW_0.001_0.12/UN_0.001_0.12/IG_0.0003/SA_0.0003'
def make():
    for a,i in enumerate(INS):
        I,c,H=base_h(i)
        for b,lev in enumerate(LEVEL):
            for r in range(REPS+4): events(I,H,lev,100000+1000*a+100*b+r,f'{R}ev/{i}_{lev}_{r}.ev')
        for ty,nm in ((0,'brk'),(1,'ord'),(2,'dly')):
            for r in range(REPS+4): events(I,H,'medium',100000+1000*a+100+r,f'{R}ev/{i}_{nm}_{r}.ev',types=(ty,))
def J(i,sc,r,pol,alg,tag='',ton=.5,**k):
    k.setdefault('ot0',OP[alg][0]); k.setdefault('oq',OP[alg][1])
    return f'job=on id={i}|{sc}|{r}|{tag or pol+"-"+alg} inst={R}inst/{i}.txt ev={R}ev/{i}_{sc}_{r}.ev base={R}ev/{i}.base qt={R}ev/{i}.q pol={pol} alg={alg} ton={ton} seed={r+1} '+' '.join(f'{a}={b}' for a,b in k.items())
