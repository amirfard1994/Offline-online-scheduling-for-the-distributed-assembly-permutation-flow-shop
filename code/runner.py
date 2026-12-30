import subprocess,concurrent.futures as cf,random
EXE='/home/claude/srw/code/srdap'
def run(jobs,out,workers=2,chunk=8,shuffle=True):
    idx=list(range(len(jobs))); random.Random(0).shuffle(idx) if shuffle else None
    ch=[idx[i:i+chunk] for i in range(0,len(idx),chunk)]
    def f(c):
        r=subprocess.run([EXE],input='\n'.join(jobs[i] for i in c),capture_output=True,text=True); assert r.returncode==0,r.stderr[-500:]; return r.stdout
    with cf.ThreadPoolExecutor(workers) as ex, open(out,'w') as o:
        for t in ex.map(f,ch): o.write(t); o.flush()
