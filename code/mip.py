# Position-based MIP for the offline problem (state at tau=0) and the online problem (dumped state)
import highspy,numpy as np,json,sys,time
from gen import read
def offline_state(I):
    F,M,N,S=I['F'],I['M'],I['N'],I['S']
    return dict(offline=True,tau=0,omega=0,Cref=1,resv=0,bAsm=0,al=I['al'],uC=[0]*F,uE=[0]*F,doneMax=[0]*F,free=[1]*N,as0=[-1]*N,succ0=[-1]*N,asmd=[0]*S,prod=I['prod'],pb=I['pb'],rel=[0]*S,R=[[0]*M]*F,cur=[[0]*M]*F,pre=[[]]*F,done=[[]]*F,p=I['p'].tolist(),w=I['w'].tolist())
def solve(I,st,UB,tl=900,threads=1):
    t0=time.time(); off=st.get('offline',False); F,M,T=I['F'],I['M'],I['T']; p=np.array(st['p']); w=st['w']; N=len(p); S=len(st['pb']); prod=[int(x) for x in st['prod']]; pb=st['pb']; tau=st['tau']; al=st['al']
    fr=[n for n in range(N) if st['free'][n]]; h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',float(tl)); h.setOptionValue('threads',threads); h.setOptionValue('mip_rel_gap',1e-6)
    B=highspy.HighsVarType.kInteger; bv=lambda:h.addVariable(0,1,type=B); cv=lambda:h.addVariable(0,highspy.kHighsInf); ad=h.addConstr
    # admissible-speed lower bounds
    pmin=p.min(2); up=[s for s in range(S) if not st['asmd'][s]]; pbm=min(pb[s] for s in up)
    K=[]
    for f in range(F):
        kk=len(fr)
        for m in range(M):
            s=max(st['R'][f][m],tau); q=sorted(pmin[n][m] for n in fr if w[n][f]); c=0
            for x in q:
                if s+x+al[f]+pbm>UB+1e-6: break
                s+=x;c+=1
            kk=min(kk,c)
        K.append(kk)
    X={(n,k,f):bv() for f in range(F) for k in range(K[f]) for n in fr if w[n][f]}; z={(m,t,f):bv() for m in range(M) for t in range(T) for f in range(F)}
    Dd={(k,m,f):cv() for f in range(F) for k in range(K[f]) for m in range(M)}; C={q:cv() for q in Dd}; L=[cv() for f in range(F)]; r={s:cv() for s in up}; cm=cv()
    Y={(n,f):sum(X[n,k,f] for k in range(K[f]) if (n,k,f) in X) for n in fr for f in range(F) if w[n][f] and K[f]}
    for n in fr: ad(sum(Y[n,f] for f in range(F) if (n,f) in Y)==1)
    chg=[]
    for f in range(F):
        cur=[int(a) for a in st['cur'][f]]
        for m in range(M): ad(sum(z[m,t,f] for t in range(T))==1)
        sel=[(m,t) for m in range(M) for t in range(T) if off or t!=cur[m]]; fac=1 if off else st['resv']
        ad(sum(float(I['cost'][m][t])*z[m,t,f] for m,t in sel)<=fac*I['psi']-st['uC'][f]) ; ad(sum(float(I['en'][m][t])*z[m,t,f] for m,t in sel)<=fac*I['phi']-st['uE'][f]); ad(sum(float(I['wk'][m][t])*z[m,t,f] for m in range(M) for t in range(T))>=I['rho'])
        if not off: chg+=[z[m,t,f] for m,t in sel]
        H=[max(st['R'][f][m],tau) for m in range(M)]; last=[None]*M; ad(L[f]>=max(tau,st['doneMax'][f]) if (st['pre'][f] or st['done'][f]) else L[f]>=0)
        for (n,j,e) in st['pre'][f]:
            prev=None
            for m in range(j,M):
                c=cv(); d=sum(float(p[n][m][t])*z[m,t,f] for t in range(T)); ad(c>=H[m]+d); ad(c>=(e if prev is None else prev)+d)
                if last[m] is not None: ad(c>=last[m]+d)
                last[m]=c;prev=c
            ad(L[f]>=(prev if prev is not None else e))
        occ=[sum(X[n,k,f] for n in fr if (n,k,f) in X) for k in range(K[f])]
        for k in range(K[f]):
            ad(occ[k]<=1); 
            if k: ad(occ[k]<=occ[k-1])
            for m in range(M):
                for t in range(T):
                    pm=max(float(p[n][m][t]) for n in fr); ad(Dd[k,m,f]>=sum(float(p[n][m][t])*X[n,k,f] for n in fr if (n,k,f) in X)-pm*(1-z[m,t,f]))
                ad(Dd[k,m,f]>=sum(float(pmin[n][m])*X[n,k,f] for n in fr if (n,k,f) in X))
                ad(C[k,m,f]>=H[m]+Dd[k,m,f])
                if k: ad(C[k,m,f]>=C[k-1,m,f]+Dd[k,m,f])
                elif last[m] is not None: ad(C[k,m,f]>=last[m]+Dd[k,m,f])
                if m: ad(C[k,m,f]>=C[k,m-1,f]+Dd[k,m,f])
            ad(L[f]>=C[k,M-1,f]-(UB*2)*(1-occ[k]))
        if K[f]:
            for m in range(M): # machine-load inequality
                tl_=min(sum(pmin[n][m+1:]) for n in fr); hd=min(sum(pmin[n][:m]) for n in fr); ad(L[f]>=(max(H[m],H[0]+hd)+tl_)*occ[0]+sum(float(pmin[n][m])*Y[n,f] for n in fr if (n,f) in Y))
            if off or True:
                for n in fr:
                    if (n,f) in Y: ad(L[f]>=tau*Y[n,f])
        for n in st['done'][f]+[q[0] for q in st['pre'][f]]: ad(r[prod[int(n)]]>=L[f]+al[f])
        for n in fr:
            if (n,f) in Y: ad(r[prod[n]]>=L[f]+al[f]-(UB*2)*(1-Y[n,f])); ad(r[prod[n]]>=(max(H[0],0)+al[f]+float(pmin[n].sum()))*Y[n,f])
    for s in up: ad(r[s]>=max(st['rel'][s],0))
    P=len(up); V={(s,k):bv() for s in up for k in range(P)}; b=[cv() for k in range(P)]
    for s in up: ad(sum(V[s,k] for k in range(P))==1)
    for k in range(P):
        ad(sum(V[s,k] for s in up)==1); ad(b[k]>=(st['bAsm'] if k==0 else b[k-1]+sum(pb[s]*V[s,k-1] for s in up)))
        for s in up: ad(b[k]>=r[s]-(UB*2)*(1-V[s,k]))
    ad(cm>=b[-1]+sum(pb[s]*V[s,P-1] for s in up)); ad(cm<=UB+1e-6) if off else None
    for s in up: ad(cm>=r[s]+pb[s])
    obj=cm
    if not off:
        om=st['omega']; old=[n for n in fr if st['as0'][n]>=0]; prs=[(n,int(st['succ0'][n])) for n in fr if st['succ0'][n]>=0]; g=[]
        for (n,i) in prs:
            q=h.addVariable(0,1);g.append(q)
            for f in range(F):
                for k in range(K[f]):
                    if (n,k,f) in X: ad(q<=1-X[n,k,f]+(X[i,k+1,f] if (i,k+1,f) in X else 0))
        sd=0
        if old: sd=sd+sum(1-(Y[n,int(st['as0'][n])] if (n,int(st['as0'][n])) in Y else 0) for n in old)*(1/3/len(old))
        if prs: sd=sd+sum(1-q for q in g)*(1/3/len(prs))
        sd=sd+sum(chg)*(1/3/(F*M)); obj=cm*((1-om)/st['Cref'])+om*sd
    h.minimize(obj); inf=h.getInfo(); ms=str(h.getModelStatus()).split('.')[-1]
    return dict(status=ms,obj=inf.objective_function_value,bound=inf.mip_dual_bound,time=time.time()-t0,nv=h.getNumCol(),nc=h.getNumRow(),nb=len(X)+len(z)+len(V))
if __name__=='__main__':
    i,UB,tl=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); I=read(f'../inst/{i}.txt'); print(i,json.dumps(solve(I,offline_state(I),UB,tl)),flush=True)
