import pandas as pd,numpy as np,os
from scipy import stats
from an_on import load
R='/home/claude/srw/'
def sens():
    s=load('sens.csv'); o=load(); m=o[o.sc.eq('medium')&o.inst.str.startswith('L')].copy()
    m['meth']=m.meth.map({'RS-RL':'RS','ER-RL':'base','ER-RLC':'RLC_ton0.5','ER-RW':'RW_ton0.5','SER-RL':'kap0.01'}); m=m.dropna(subset=['meth'])
    s=s[s.sc.eq('medium')]; a=pd.concat([m,s]); rs=m[m.meth=='RS'].set_index('scen').C; a['red']=100*(1-a.C/a.scen.map(rs)); a['ddeg']=a.deg; return a
def types():
    s=load('sens.csv'); return s[s.sc.isin(['brk','ord','dly'])]
if __name__=='__main__':
    a=sens(); print(a.groupby('meth')[['deg','red','SD','mv','nres','nev','cpu']].agg('mean').round(3).assign(n=a.groupby('meth').size()).to_string())
    p=a.pivot(index='scen',columns='meth',values='C')
    for t in ('0.05','0.1','0.25','1.0'):
        for q in('RLC','RW'): x=(p[f'RL_ton{t}']-p[f'{q}_ton{t}']).round(6); print(t,q,(x<0).sum(),(x==0).sum(),(x>0).sum(),stats.wilcoxon(x[x!=0]).pvalue if (x!=0).sum()>5 else None)
    t=types(); q=t.pivot(index=['sc','scen'],columns='meth',values='C'); c=t.groupby(['sc','scen']).C0.first()
    for ty,g in q.groupby(level=0): c0=c.loc[g.index]; h=g.RS>c0+1e-6; z=(g.RS-g.ER).round(6); print(ty,len(g),'hit',h.sum(),'degRS',(100*(g.RS/c0-1)).mean().round(2),'degER',(100*(g.ER/c0-1)).mean().round(2),'REC',round(100*z.sum()/(g.RS-c0).sum(),2),(z>0).sum(),(z==0).sum(),(z<0).sum(),stats.wilcoxon(z[z!=0]).pvalue)
    if os.path.exists(R+'res/tight.csv'):
        d=load('tight.csv'); d['b']=d.inst.str.split('b').str[1]; d['i']=d.inst.str.split('b').str[0]; print(len(d)); print(d.groupby(['b','meth'])[['C0','C','deg','sw','SD']].mean().round(3).to_string()); print(d.groupby(['i','b']).C0.first().unstack())
