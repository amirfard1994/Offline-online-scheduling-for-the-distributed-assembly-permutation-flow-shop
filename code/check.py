# independent check of a realised online schedule from its event log
import sys,collections
from gen import read
def check(inst,evf,log):
    I=read(inst); P=[a.tolist() for a in I['p']]; W=[list(a) for a in I['w']]; prod=list(I['prod']); pb=list(I['pb']); M,T,F=I['M'],I['T'],I['F']
    toks=iter(open(evf).read().split()); K=int(next(toks)); ords=[]
    for _ in range(K):
        ty=int(next(toks)); t=float(next(toks))
        if ty==0: [next(toks) for _ in range(3)]
        elif ty==2: [next(toks) for _ in range(2)]
        else:
            k=int(next(toks)); b=float(next(toks)); c=[]
            for _ in range(k): c.append(([[float(next(toks)) for _ in range(T)] for _ in range(M)],[int(next(toks)) for _ in range(F)]))
            ords.append((t,b,c))
    O=collections.defaultdict(dict); mach=collections.defaultdict(list); down=[]; ship=[]; asm={}; rel={}; C=None; oi=0
    for l in open(log):
        x=l.split()
        if x[0]=='E' and x[1]=='0': down.append((int(x[3]),int(x[4]),float(x[2]),float(x[5])))
        if x[0]=='E' and x[1]=='1':
            t,b,c=ords[oi];oi+=1;assert abs(t-float(x[2]))<1e-5; pb.append(b)
            for p,w in c: rel[len(prod)]=t; prod.append(len(pb)-1);P.append(p);W.append(w)
        if x[0]=='O': f,n,m,s,e,t=int(x[1]),int(x[2]),int(x[3]),float(x[4]),float(x[5]),int(x[6]); assert m not in O[n]; O[n][m]=(f,s,e,t); mach[f,m].append((s,e,n)); assert W[n][f]; assert abs(e-s-P[n][m][t])<1e-6
        if x[0]=='X': f,n,m=int(x[1]),int(x[2]),int(x[3]); q=O[n].pop(m); mach[f,m].remove((q[1],q[2],n))
        if x[0]=='S': ship.append([int(x[1]),float(x[2]),float(x[3]),[int(z) for z in x[5:]]])
        if x[0]=='D':
            for s in ship:
                if s[0]==int(x[1]) and abs(s[1]-float(x[2]))<1e-6: s[2]=float(x[3])
        if x[0]=='A': asm[int(x[1])]=(float(x[2]),float(x[3]))
        if x[0]=='C': C=float(x[1])
    N=len(prod); assert set(O)==set(range(N)) and all(len(O[n])==M for n in O),'every operation done once'
    for n in O:
        assert len({O[n][m][0] for m in range(M)})==1
        for m in range(1,M): assert O[n][m][1]>=O[n][m-1][2]-1e-6
        assert O[n][0][1]>=rel.get(n,0)-1e-6
    for k,v in mach.items():
        v.sort(); assert all(a[1]<=b[0]+1e-6 for a,b in zip(v,v[1:]))
        for f,m,t,d in down:
            if (f,m)==k: assert all(e<=t+1e-6 or s>=t+d-1e-6 for s,e,n in v),'operation on a failed machine'
    for f in range(F): # permutation: same order on all machines
        o=[[n for s,e,n in mach[f,m]] for m in range(M)]; assert all(a==o[0] for a in o)
    arr={}
    for f,d,a,c in ship:
        assert a>=d+I['al'][f]-1e-6
        for n in c: assert n not in arr and O[n][0][0]==f and O[n][M-1][2]<=d+1e-6; arr[n]=a
    assert len(arr)==N and len(asm)==len(pb)
    for s,(a,b) in asm.items(): assert abs(b-a-pb[s])<1e-6 and all(arr[n]<=a+1e-6 for n in range(N) if prod[n]==s)
    z=sorted(asm.values()); assert all(x[1]<=y[0]+1e-6 for x,y in zip(z,z[1:])); assert abs(max(x[1] for x in z)-C)<1e-5
    return C
if __name__=='__main__': print(check(*sys.argv[1:4]))
