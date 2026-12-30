import pandas as pd,numpy as np
from scipy import stats
R='/home/claude/srw/'
def load(f='online.csv'):
    d=pd.read_csv(R+'res/'+f,header=None,names='id alg pol seed C0 C nev nb no nd nres cpu mxc SD mv sw'.split()); d[['inst','sc','rep','meth']]=d.id.str.split('|',expand=True,regex=False); d['deg']=100*(d.C/d.C0-1); d['scen']=d.inst+'|'+d.sc+'|'+d.rep; return d
if __name__=='__main__':
    d=load(); p=d.pivot(index='scen',columns='meth',values='C').dropna(subset=['RS-RL']); q=d.pivot(index='scen',columns='meth',values='deg')
    c0=d.groupby('scen').C0.first(); print(len(d)); 
    for m in p.columns:
        x=p[[m,'RS-RL']].dropna() if m!='RS-RL' else p[[m]]; b=(p['RS-RL']-c0).loc[x.index]; ok=b>1e-6
        print(m,len(x),'deg',round(q[m].dropna().mean(),2),'REC(pooled)',round(100*(p['RS-RL']-p[m]).loc[x.index].sum()/b.sum(),2),'worse than RS',int((p[m]>p['RS-RL']+1e-6).sum()))
    P=p.dropna(subset=[c for c in p.columns if c.startswith('ER')]); print(len(P)); print((100*(P.sub(P['ER-RL'],axis=0)).div(P['ER-RL'],axis=0)).mean().round(3))
    for m in [c for c in p.columns if c!='ER-RL']:
        x=p[['ER-RL',m]].dropna(); z=(x['ER-RL']-x[m]).round(6); z=z[z!=0]; print(m,len(x),'W/T/L',int((x['ER-RL']<x[m]-1e-6).sum()),int(((x['ER-RL']-x[m]).abs()<=1e-6).sum()),int((x['ER-RL']>x[m]+1e-6).sum()),'p',stats.wilcoxon(z).pvalue if len(z)>5 else None)
    print(d.groupby('meth')[['SD','mv','sw','nres','cpu']].mean().round(3))
    d['size']=d.inst.str[:2]; print(d.pivot_table(index=['size','sc'],columns='meth',values='deg').round(2))
