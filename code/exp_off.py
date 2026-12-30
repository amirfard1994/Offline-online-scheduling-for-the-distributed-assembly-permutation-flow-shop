import sys,time; sys.path.insert(0,'/home/claude/srw/code')
from runner import run; from gen import read
R='/home/claude/srw/'; INS=[f'SP{k}' for k in range(1,10)]+[f'LP{k}' for k in range(10,19)]
N={i:read(f'{R}inst/{i}.txt')['N'] for i in INS}
t=time.time()
run([f'job=off id={i} inst={R}inst/{i}.txt alg={a} tl={0.05*N[i]} seed={s} full=1 ops=1' for i in INS for s in range(1,11) for a in ('RL','RW','UN','IG','VNS','SA')],R+'res/offline.csv',chunk=6)
print('offline',time.time()-t)
run([f'job=on id={i} inst={R}inst/{i}.txt ev={R}ev/none.ev pol=RS alg=RL tl={0.2*N[i]} seed=100 saveb={R}ev/{i}.base saveq={R}ev/{i}.q' for i in INS],R+'res/base.csv',chunk=1)
print(open(R+'res/base.csv').read(),time.time()-t)
