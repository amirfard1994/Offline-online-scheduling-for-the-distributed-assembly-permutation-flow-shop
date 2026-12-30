# Offline tuning of the first RL-ALNS version: L27 orthogonal array, main effects and shares of the sums of squares
import pandas as pd,numpy as np
R='/home/claude/srw/res/'
LEV=dict(theta=[.001,.003,.01],zeta=[.05,.1,.2],mu=[.1,.3,.5],gamma=[.3,.6,.9],eps=[.05,.1,.2])
GEN=dict(theta=(1,0,0),zeta=(0,1,0),mu=(0,0,1),gamma=(1,1,1),eps=(1,2,0)) # columns of the array (modulo 3)
def load():
    d=pd.read_csv(R+'tune.csv',header=None).iloc[:,:5]; d.columns='id alg seed c0 c'.split(); d[['a','k','inst']]=d.id.str.extract(r'(\w+?)_(\w+)_(T\d)'); d['rpd']=100*(d.c/d.groupby('inst').c.transform('min')-1); return d
def l27():
    d=load(); g=d[d.a=='RL'].groupby('k').rpd.mean(); g.index=g.index.astype(int); g=g.sort_index(); t=pd.DataFrame({'run':g.index+1}); x=np.array([[i//9,i//3%3,i%3] for i in range(27)])
    for k,v in GEN.items(): t[k]=[LEV[k][j] for j in (x@np.array(v))%3]
    t['rpd']=g.values; return t
def effects():
    t=l27(); G=t.rpd.mean(); tot=((t.rpd-G)**2).sum(); r={}
    for k in LEV: m=t.groupby(k).rpd.mean(); r[k]=dict(m=m.round(3).tolist(),range=round(m.max()-m.min(),3),share=round(100*9*((m-G)**2).sum()/tot,1))
    r['residual']=round(100-sum(v['share'] for v in r.values()),1); return r
if __name__=='__main__':
    t=l27(); t.round(3).to_csv(R+'tune_L27.csv',index=False)
    for k,v in effects().items(): print(k,v)
    d=load(); print(d[d.a!='RL'].groupby(['a','k']).rpd.mean().round(2).to_string())
