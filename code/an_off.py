import pandas as pd,numpy as np
from scipy import stats
R='/home/claude/srw/'
d=pd.read_csv(R+'res/offline.csv',header=None,names='id alg seed c0 c lb t it tb sol trace ops'.split())
A=['RL','RW','UN','IG','VNS','SA']; INS=[f'SP{k}' for k in range(1,10)]+[f'LP{k}' for k in range(10,19)]
g=d.groupby(['id','alg']).c.agg(['min','mean','std','max']).unstack().reindex(INS)
best=d.groupby('id').c.min()
if __name__=='__main__':
    print(g['min'][A].round(1).to_string());print(g['mean'][A].round(2).to_string())
    d['rpd']=100*(d.c/d.id.map(best)-1); print(d.groupby(['id','alg']).rpd.mean().unstack().reindex(INS)[A].round(2).to_string())
    L=d[d.id.str.startswith('L')]; print('large ARPD',L.groupby('alg').rpd.mean().round(3).to_dict(),'all',d.groupby('alg').rpd.mean().round(3).to_dict())
    print('it',d.groupby('alg').it.mean().round(0).to_dict()); m=g['mean']
    for a in A[1:]:
        for nm,sub in(('inst means',m),):
            x=(sub['RL']-sub[a]).round(9); nz=x[x!=0]; print(a,'inst-level wins',int((x<0).sum()),'ties',int((x==0).sum()),'loss',int((x>0).sum()),'wilcoxon p',stats.wilcoxon(nz).pvalue)
        w=L[L.alg.isin(['RL',a])].pivot(index=['id','seed'],columns='alg',values='c'); print('   large',stats.wilcoxon(m.loc[INS[9:],'RL'],m.loc[INS[9:],a]).pvalue)
    print('friedman',stats.friedmanchisquare(*[m.loc[INS[9:],a] for a in A])); print('rank',m.loc[INS[9:],A].rank(axis=1).mean().round(2).to_dict())
    print(d.groupby('id')[['lb','c','c0']].min().reindex(INS))
