# builds every table of Section 6 from the result files
import pandas as pd,numpy as np,json
from scipy import stats
from an_off import d as OFF,g as G,A,INS
from an_on import load
R='/home/claude/srw/'; T='/home/claude/srw/tex/tables/'
import os; os.makedirs(T,exist_ok=True)
NM=dict(RL='RL-ALNS',RW='RW-ALNS',UN='UN-ALNS',IG='IG',VNS='VNS',SA='SA')
f=lambda x,k=2:f'{x:.{k}f}'
def b(v,m,k=2): return ('\\textbf{%s}' if abs(v-m)<5*10**(-k-1) else '%s')%f(v,k)
def w(n,s): open(T+n+'.tex','w').write(s)
def offline():
    o='';lb=OFF.groupby('id').lb.first(); best=OFF.groupby('id').c.min(); OFF['rpd']=100*(OFF.c/OFF.id.map(best)-1); rp=OFF.groupby(['id','alg']).rpd.mean().unstack(); sd=G['std']
    for i in INS:
        mn=G['min'].loc[i,A].min(); me=G['mean'].loc[i,A].min()
        o+=i+' & '+f(lb[i],1)+' & '+' & '.join(b(G['min'].loc[i,a],mn,1)+' & '+b(G['mean'].loc[i,a],me)+' & '+f(sd.loc[i,a]) for a in A)+' \\\\\n'
        if i=='SP9': o+='\\midrule\n'
    for nm,s in(('Small',INS[:9]),('Large',INS[9:])): o+=('\\midrule\n' if nm=='Small' else '')+f'ARPD {nm.lower()} & & '+' & '.join('\\multicolumn{3}{c}{%s}'%b(rp.loc[s,a].mean(),rp.loc[s,A].mean().min()) for a in A)+' \\\\\n'
    w('offline',o)
def test_off():
    m=G['mean']; o=''; L=INS[9:]; ps=[]
    for a in A[1:]: x=(m.loc[L,'RL']-m.loc[L,a]).round(9); ps.append((a,int((x<0).sum()),int((x==0).sum()),int((x>0).sum()),stats.wilcoxon(x[x!=0]).pvalue))
    ps=holm(ps); 
    for a,i,j,k,p,h in ps: o+=f'{NM[a]} & {i}/{j}/{k} & {p:.4f} & {h:.4f} \\\\\n'
    w('testoff',o); return ps
def holm(ps):
    k=sorted(range(len(ps)),key=lambda i:ps[i][-1]); out=[None]*len(ps); c=0
    for r,i in enumerate(k): c=max(c,min(1,ps[i][-1]*(len(ps)-r))); out[i]=ps[i]+(c,)
    return out
if __name__=='__main__': offline(); print(test_off()); print(open(T+'offline.tex').read()[:600])

def boot(x,g,n=4000,seed=1):
    r=np.random.default_rng(seed); ks=x.groupby(g).mean().values; b=[r.choice(ks,len(ks)).mean() for _ in range(n)]; return np.percentile(b,[2.5,97.5])
def pooled(d,m):
    p=d.pivot(index='scen',columns='meth',values='C'); c0=d.groupby('scen').C0.first(); x=p[[m,'RS-RL']].dropna(); return 100*(x['RS-RL']-x[m]).sum()/(x['RS-RL']-c0.loc[x.index]).sum()
LV=['low','medium','high']
def policies():
    d=load(); o=''
    for l in LV:
        for k,(m,n) in enumerate((('RS-RL','RS'),('SER-RL','SER'),('ER-RL','ER'),('CR-RL','CR'))):
            s=d[d.sc.eq(l)]; q=s[s.meth==m]
            if not len(q): continue
            o+=f"{l.capitalize() if k==0 else ''} & {n} & {q.C.mean():.1f} & {q.deg.mean():.2f} & {pooled(s,m) if m!='RS-RL' else 0:.2f} & {q.nres.mean():.1f} & {q.mv.mean():.1f} & {q.cpu.mean():.2f} \\\\\n"
        o+='\\midrule\n' if l!='high' else ''
    w('policies',o)
    p=d.pivot(index='scen',columns='meth',values='C'); r={}
    for a,b_ in (('ER-RL','RS-RL'),('SER-RL','ER-RL'),('CR-RL','ER-RL')):
        x=p[[a,b_]].dropna(); z=(x[a]-x[b_]).round(6); rel=100*(1-x[a]/x[b_]); r[a,b_]=((z<0).sum(),(z==0).sum(),(z>0).sum(),stats.wilcoxon(z[z!=0]).pvalue,rel.mean(),boot(rel,x.index.str.split('|').str[0]))
    return r
AO=['RL','RLC','RW','UN','IG','SA']; NO=dict(RL='RL-ALNS',RLC='RL-ALNS (no transfer)',RW='RW-ALNS',UN='UN-ALNS',IG='IG',SA='SA')
def online_alg():
    d=load(); p=d.pivot(index='scen',columns='meth',values='C'); g=d.pivot_table(index='sc',columns='meth',values='deg'); ps=[]
    for a in AO[1:]: z=(p['ER-RL']-p['ER-'+a]).round(6); ps.append((a,(z<0).sum(),(z==0).sum(),(z>0).sum(),stats.wilcoxon(z[z!=0]).pvalue))
    H={x[0]:x for x in holm(ps)}; o=''
    for a in AO:
        o+=NO[a]+' & '+' & '.join(b(g.loc[l,'ER-'+a],min(g.loc[l,'ER-'+k] for k in AO)) for l in LV)+f" & {pooled(d,'ER-'+a):.2f}"+(f" & {H[a][1]}/{H[a][2]}/{H[a][3]} & {pv(H[a][5])}" if a!='RL' else ' & -- & --')+' \\\\\n'
    w('onlinealg',o); return H
def pv(p): return '$<$0.0001' if p<1e-4 else f'{p:.4f}'
def epochs():
    from an_ep import ep; o=''; out={}
    for fn,t in (('epoch05.csv','0.05'),('epoch.csv','0.5')):
        d=ep(fn); d=d[d.n>=2]; bst=d[AO].min(axis=1); ps=[]
        for a in AO[1:]:
            x=(d.RL-d[a]).round(8); s=d.assign(x=x).groupby(['inst','sc','rep']).x.mean().round(9); ps.append((a,(x<0).sum(),(x==0).sum(),(x>0).sum(),stats.wilcoxon(s[s!=0]).pvalue))
        H={x[0]:x for x in holm(ps)}; out[t]=(len(d),H); gp={a:100*(d[a]/bst-1).mean() for a in AO}
        for k,a in enumerate(AO): o+=(t+' s' if k==0 else '')+f" & {NO[a]} & {b(gp[a],min(gp.values()),3)} & {100*(1-d[a]/d.rs).mean():.2f} & "+(f"{H[a][1]}/{H[a][2]}/{H[a][3]} & {pv(H[a][5])}" if a!='RL' else '-- & --')+' \\\\\n'
        o+='\\midrule\n' if t=='0.05' else ''
    w('epochs',o); return out
def types_():
    from an_sens import types; t=types(); q=t.pivot(index=['sc','scen'],columns='meth',values='C'); c=t.groupby(['sc','scen']).C0.first(); o=''
    for ty,n in (('brk','Machine breakdowns'),('dly','Transportation delays'),('ord','New orders')):
        g=q.loc[ty]; c0=c.loc[ty]; z=(g.ER-g.RS).round(6); o+=f"{n} & {(100*(g.RS/c0-1)).mean():.2f} & {(100*(g.ER/c0-1)).mean():.2f} & {-100*z.sum()/(g.RS-c0).sum():.2f} & {(z<0).sum()}/{(z==0).sum()}/{(z>0).sum()} & {pv(stats.wilcoxon(z[z!=0]).pvalue)} \\\\\n"
    w('types',o)
def tight():
    d=load('tight.csv'); d['b']=d.inst.str.split('b').str[1]; d['i']=d.inst.str.split('b').str[0]; g=d.groupby(['b','meth'])[['C0','C','deg','sw']].mean(); o=''; r={}
    for bb in ('0.8','0.6','0.4'):
        for k,(m,n) in enumerate((('RS0','RS'),('ER0','ER, $\\rho=0$'),('ER0.25','ER, $\\rho=0.25$'),('ER0.5','ER, $\\rho=0.5$'))):
            x=g.loc[(bb,m)]; o+=f"{bb if k==0 else ''} & {n} & {x.C0:.1f} & {x.C:.1f} & {x.deg:.2f} & {x.sw:.1f} \\\\\n"
        o+='\\midrule\n' if bb!='0.4' else ''
        p=d[d.b==bb].assign(s=lambda x:x.i+'|'+x.rep).pivot(index='s',columns='meth',values='C').dropna()
        for u,v in (('ER0.25','ER0'),('ER0.5','ER0')): z=(p[u]-p[v]).round(6); r[bb,u]=((z<0).sum(),(z==0).sum(),(z>0).sum(),stats.wilcoxon(z[z!=0]).pvalue if (z!=0).sum()>5 else None,(100*(1-p[u]/p[v])).mean())
    w('tight',o); return r
def mips():
    A=json.load(open(R+'res/mip_off.json')); o=''; rl=G['min']['RL']; t=OFF[OFF.alg=='RL'].groupby('id').tb.mean(); lb=OFF.groupby('id').lb.first()
    for x in A:
        i=x['id']; opt=x['status']=='kOptimal'; ob=x['obj'] if x['obj']<1e9 else None
        o+=f"{i} & {x['nb']} & {(f(ob,1) if ob else '--')} & {f(x['bound'],1) if x['bound']>-1e9 else '--'} & {x['time']:.1f} & {lb[i]:.1f} & {rl[i]:.1f} & {(f(100*(rl[i]/ob-1)) if opt else '--')} \\\\\n"
    w('mipoff',o); B=pd.DataFrame(json.load(open(R+'res/mip_on.json'))); return A,B
if __name__=='__main__':
    print(policies()); print(online_alg()); types_()
    for fn in (epochs,tight,mips):
        try: print(fn())
        except Exception as e: print(fn.__name__,repr(e)[:150])
    for n in ('policies','onlinealg','types'): print(open(T+n+'.tex').read())
