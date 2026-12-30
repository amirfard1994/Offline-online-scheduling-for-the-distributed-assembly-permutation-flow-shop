import pandas as pd,numpy as np
from scipy import stats
R='/home/claude/srw/'
def ep(fn):
    rows=[]; seen={}
    for l in open(R+'res/'+fn):
        if l[0]!='@': continue
        x=l[1:].strip().split(','); i,s,r,_=x[0].split('|'); q=dict(inst=i,sc=s,rep=r,tau=float(x[1]),n=int(x[2]),rs=float(x[3]),rsC=float(x[4]))
        for a in x[5:]: k,z,c,sd=a.split(':'); k=k.split('_')[0]; q[k]=float(z);q[k+':C']=float(c);q[k+':S']=float(sd)
        rows.append(q)
    return pd.DataFrame(rows)
AL=['RL','RLC','RW','UN','IG','SA']
def summ(d):
    b=d[AL].min(axis=1); out={}
    for a in AL: out[a]=dict(gap=100*(d[a]/b-1).mean(),best=100*(d[a]<=b+1e-7).mean(),imp=100*(1-d[a]/d.rs).mean(),C=100*(1-d[a+':C']/d.rsC).mean(),SD=d[a+':S'].mean())
    o=pd.DataFrame(out).T
    for a in AL[1:]:
        x=(d.RL-d[a]).round(8); y=x[x!=0]; g=d.assign(x=x).groupby(['inst','sc','rep']).x.mean().round(9); g2=g[g!=0]; o.loc[a,'W']=(x<0).sum();o.loc[a,'T']=(x==0).sum();o.loc[a,'L']=(x>0).sum();o.loc[a,'p_scen']=stats.wilcoxon(g2).pvalue
    return o.round(4)
if __name__=='__main__':
    import sys
    for f in sys.argv[1:]:
        d=ep(f); print(f,len(d),(d.n>=10).sum()); print(summ(d[d.n>=2]).to_string()); 
        L=d[d.inst.str.startswith('L')&(d.n>=30)]; print('large n>=30',len(L)); print(summ(L).to_string())
