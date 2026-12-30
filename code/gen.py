import numpy as np,sys,json
def read(fn):
    t=iter(open(fn).read().split()); g=lambda k,f=float:[f(next(t)) for _ in range(k)]
    F,S,N,M,T=g(5,int); prod=g(N,int); p=np.array(g(N*M*T)).reshape(N,M,T); w=np.array(g(N*F,int)).reshape(N,F)
    cost=np.array(g(M*T)).reshape(M,T); en=np.array(g(M*T)).reshape(M,T); wk=np.array(g(M*T)).reshape(M,T)
    psi,phi,rho=g(3); al=g(F); pb=g(S)
    return dict(F=F,S=S,N=N,M=M,T=T,prod=prod,p=p,w=w,cost=cost,en=en,wk=wk,psi=psi,phi=phi,rho=rho,al=al,pb=pb)
def inst(fn,F,S,Np,M,T,seed):
    # generation law of the published benchmark (Fathollahi-Fard & Averbakh 2027)
    r=np.random.default_rng(seed); N=S*Np
    while True:
        pc=r.integers(2,6,(N,M)); pt=r.integers(7,11,T)/10; w=(r.random((N,F))>=.1).astype(int); 
        for n in range(N):
            if w[n].sum()==0: w[n,r.integers(F)]=1
        v=r.integers(10000,20001,(M,T)); e=r.integers(100,1001,(M,T)); k=r.integers(1,4,(M,T))
        f=lambda a:M*a.min()+.8*M*(a.max()-a.min())
        if k.max(1).sum()>=1.5*M: break
    with open(fn,'w') as o:
        o.write(f'{F} {S} {N} {M} {T}\n'+' '.join(str(n//Np) for n in range(N))+'\n')
        for a in pc: o.write(' '.join(repr(round(float(x*t),6)) for x in a for t in pt)+'\n')
        for a in w: o.write(' '.join(map(str,a))+'\n')
        for q in (v,e,k):
            for a in q: o.write(' '.join(map(str,a))+'\n')
        o.write(f"{f(v)} {f(e)} {1.5*M}\n"+' '.join(map(str,r.integers(20,101,F)))+'\n'+' '.join(map(str,r.integers(2,11,S)))+'\n')
LEVEL={'low':dict(h=12,rep=(1,3),lam=.10,dly=.10,d=(.15,.4)),'medium':dict(h=6,rep=(2,5),lam=.20,dly=.25,d=(.25,.6)),'high':dict(h=3,rep=(3,8),lam=.30,dly=.40,d=(.4,.8))}
def events(I,H,lev,seed,fn,types=(0,1,2)):
    """H: production horizon of the baseline (latest factory completion). Breakdown gaps ~ Exp(h*H) per machine, repair ~ U(rep)*mean processing time."""
    r=np.random.default_rng(seed); L=LEVEL[lev]; ev=[]; pm=I['p'].mean()
    for f in range(I['F']):
        for m in range(I['M']):
            t=0
            while True:
                t+=r.exponential(L['h']*H); d=r.uniform(*L['rep'])*pm
                if t>1.5*H: break
                ev.append((t,0,f'0 {t:.6f} {f} {m} {d:.6f}')); t+=d
    K=max(1,round(L['lam']*I['S'])); Np=round(I['N']/I['S'])
    for k in range(K):
        t=r.uniform(.05,.7)*H; s=f'1 {t:.6f} {Np} {r.integers(2,11)}'
        for i in range(Np):
            n=r.integers(I['N']); s+='\n'+' '.join(map(repr,map(float,I['p'][n].ravel())))+' '+' '.join(map(str,I['w'][n]))
        ev.append((t,1,s))
    for f in range(I['F']):
        a,t,d=r.random(),r.uniform(0,1.2)*H,r.uniform(*L['d'])*I['al'][f]
        if a<L['dly']: ev.append((t,2,f'2 {t:.6f} {f} {d:.6f}'))
    ev=sorted(e for e in ev if e[1] in types); open(fn,'w').write(f'{len(ev)}\n'+'\n'.join(e[2] for e in ev)+'\n'); return len(ev)
def pfs(I,sol):
    A=[];Cs=[];ass={}
    for f,x in enumerate(sol.split('|')):
        md,sq=x.split(':'); md=[int(c) for c in md]; sq=[int(c) for c in sq.split()]
        assert sum(I['cost'][m][t] for m,t in enumerate(md))<=I['psi']+1e-6 and sum(I['en'][m][t] for m,t in enumerate(md))<=I['phi']+1e-6 and sum(I['wk'][m][t] for m,t in enumerate(md))>=I['rho']
        C=np.zeros(I['M'])
        for n in sq:
            assert I['w'][n][f] and n not in ass; ass[n]=f; c=0
            for m in range(I['M']): c=max(c,C[m])+I['p'][n][m][md[m]]; C[m]=c
        Cs.append(C[-1]); A.append(C[-1]+I['al'][f])
    assert len(ass)==I['N']; r=[max(A[ass[n]] for n in range(I['N']) if I['prod'][n]==s) for s in range(I['S'])]
    b=0
    for s in sorted(range(I['S']),key=lambda s:r[s]): b=max(b,r[s])+I['pb'][s]
    return b,max(Cs)
