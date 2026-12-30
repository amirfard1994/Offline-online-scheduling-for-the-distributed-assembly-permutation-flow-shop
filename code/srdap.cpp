// SR-DAPFSP: offline scheduling + online rescheduling with RL-ALNS.
// Offline = epoch 0 of the online problem (tau=0, nothing frozen, no stability term).
#include <bits/stdc++.h>
using namespace std;
typedef double D;
static const int MM=8;            // max machines
static const D INF=1e18;
typedef array<signed char,MM> MV; // mode vector

struct Rng{ mt19937_64 g; Rng(uint64_t s=1):g(s){} D u(){return (g()>>11)*(1.0/9007199254740992.0);} int i(int n){return (int)(u()*n);} D ex(D mean){return -mean*log(1-u());} };

struct Inst{ int F,S,N,M,T; vector<int> prod; vector<vector<vector<D>>> p; vector<vector<int>> w; vector<vector<D>> cost,en; vector<vector<int>> wk; D psi,phi,rho; vector<D> al,pb;
 void read(const string&fn){ ifstream in(fn); if(!in){cerr<<"no "<<fn<<endl;exit(2);} in>>F>>S>>N>>M>>T; prod.resize(N); for(auto&x:prod)in>>x;
  p.assign(N,vector<vector<D>>(M,vector<D>(T))); for(auto&a:p)for(auto&b:a)for(auto&c:b)in>>c;
  w.assign(N,vector<int>(F)); for(auto&a:w)for(auto&b:a)in>>b;
  cost.assign(M,vector<D>(T)); for(auto&a:cost)for(auto&b:a)in>>b; en=cost; for(auto&a:en)for(auto&b:a)in>>b;
  wk.assign(M,vector<int>(T)); for(auto&a:wk)for(auto&b:a)in>>b; in>>psi>>phi>>rho; al.resize(F); for(auto&x:al)in>>x; pb.resize(S); for(auto&x:pb)in>>x; } };

struct Pre{int n,j; D e; D pe=0;};                        // started component: next machine j (M = none left), completion e of last frozen op
struct Ship{int f; D dep,arr; vector<int> comps;};
struct State{ D tau=0; vector<vector<D>> R; vector<vector<Pre>> pre; vector<vector<int>> done; vector<D> doneMax; vector<MV> cur; vector<D> uC,uE; vector<D> al; vector<Ship> ships; vector<char> asmd; D bAsm=0;
 vector<char> freec; vector<int> as0,succ0; int nOld=0,nPairs=0; bool offline=true; D omega=0,Cref=1,resv=0; };
struct Sol{ vector<vector<int>> seq; vector<int> md; vector<D> C,A; vector<vector<short>> cnt; D Cmax=INF,Z=INF,sec=INF,SD=0; int crit=-1,critP=-1; bool queued=false; D g()const{return Z+0.01*sec;} };

struct Prob{ Inst&I; State&S; int F,M,N,P; vector<vector<MV>> ml; vector<vector<int>> nsw; vector<D> rel; vector<D> pw; vector<int> fr;
 Prob(Inst&i,State&s):I(i),S(s){F=I.F;M=I.M;N=I.N;P=I.S; rel.assign(P,0); for(auto&sh:S.ships)for(int n:sh.comps)rel[I.prod[n]]=max(rel[I.prod[n]],sh.arr);
  for(int n=0;n<N;n++)if(S.freec[n])fr.push_back(n); pw.assign(N,0); for(int n=0;n<N;n++)for(int m=0;m<M;m++)pw[n]+=*min_element(I.p[n][m].begin(),I.p[n][m].end()); buildModes(); }
 void buildModes(){ ml.resize(F);nsw.resize(F); long tot=1; for(int m=0;m<M;m++)tot*=I.T;
  // component-independent dominance needs p_nmt = q_nm * r_t (holds for all instances): compare speeds of component 0
  for(int f=0;f<F;f++){ if(S.offline&&f>0){ml[f]=ml[0];nsw[f]=nsw[0];continue;} vector<pair<MV,int>> c;
   for(long k=0;k<tot;k++){ MV v;v.fill(0); long q=k; D cc=0,ee=0; int ww=0,ns=0; for(int m=0;m<M;m++){int t=q%I.T;q/=I.T;v[m]=t; ww+=I.wk[m][t]; if(S.offline||t!=S.cur[f][m]){cc+=I.cost[m][t];ee+=I.en[m][t];ns++;}}
    if(ww<I.rho)continue; if(S.offline?(cc>I.psi+1e-9||ee>I.phi+1e-9):(ns>0&&(cc>S.resv*I.psi-S.uC[f]+1e-9||ee>S.resv*I.phi-S.uE[f]+1e-9)))continue; c.push_back({v,S.offline?0:ns}); }
   auto dom=[&](const pair<MV,int>&a,const pair<MV,int>&b,bool&strict){strict=false; if(a.second>b.second)return false; if(a.second<b.second)strict=true; for(int m=0;m<M;m++){D x=I.p[0][m][a.first[m]],y=I.p[0][m][b.first[m]]; if(x>y+1e-12)return false; if(x<y-1e-12)strict=true;} return true;};
   vector<pair<MV,int>> k; for(auto&a:c){bool bad=false; for(size_t j=0;j<k.size();){bool st; if(dom(k[j],a,st)){bad=true;break;} if(dom(a,k[j],st)){k[j]=k.back();k.pop_back();}else j++;} if(!bad)k.push_back(a);} 
   stable_sort(k.begin(),k.end(),[](const pair<MV,int>&a,const pair<MV,int>&b){return a.second<b.second;});
   for(auto&a:k){ml[f].push_back(a.first);nsw[f].push_back(a.second);} if(k.empty()){cerr<<"no admissible modes\n";exit(3);} } }
 inline D pt(int n,int m,const MV&v)const{return I.p[n][m][v[m]];}
 void heads(int f,const MV&v,D*H,D&pe)const{ for(int m=0;m<M;m++)H[m]=max(S.R[f][m],S.tau); pe=0; for(auto&q:S.pre[f]){D c=q.e; for(int m=q.j;m<M;m++){c=max(c,H[m])+pt(q.n,m,v);H[m]=c;} pe=max(pe,c);} }
 D run(int f,const MV&v,const vector<int>&s)const{ D H[MM],pe; heads(f,v,H,pe); D c=pe; for(int n:s){c=0;for(int m=0;m<M;m++){c=max(c,H[m])+pt(n,m,v);H[m]=c;}} return max(c,pe); }
 bool open(int f,size_t ns)const{return ns||S.pre[f].size()||S.done[f].size();}
 D arr(int f,D C,size_t ns)const{ if(!open(f,ns))return -1; return max(max(S.tau,S.doneMax[f]),C)+S.al[f]; }
 // assembly stage: nondecreasing release-time order
 D assemble(const D*r,D&sec,int*cp=0,bool*qd=0)const{ int o[64],k=0; D sum=0; for(int s=0;s<P;s++)if(!S.asmd[s]&&r[s]>=0){int j=k++; while(j>0&&r[o[j-1]]>r[s]){o[j]=o[j-1];j--;} o[j]=s; sum+=r[s];}
  D b=max(S.bAsm,S.offline?0.0:0.0); int st=-1; int blk=0; for(int i=0;i<k;i++){D x=r[o[i]]; if(x>=b){b=x;st=o[i];blk=1;}else blk++; b+=I.pb[o[i]];} sec=k?sum/k:0; if(cp)*cp=st; if(qd)*qd=blk>1; return b; }
 void rels(const Sol&s,D*r)const{ for(int q=0;q<P;q++)r[q]=rel[q]>0?rel[q]:-1; for(int f=0;f<F;f++)if(s.A[f]>=0)for(int q=0;q<P;q++)if(s.cnt[f][q])r[q]=max(r[q],s.A[f]); }
 D stab(const Sol&s)const{ if(S.offline)return 0; int mv=0,ok=0,sw=0; for(int f=0;f<F;f++){sw+=nsw[f][s.md[f]]; auto&q=s.seq[f]; for(size_t i=0;i<q.size();i++){int n=q[i]; if(S.as0[n]>=0&&S.as0[n]!=f)mv++; if(i+1<q.size()&&S.succ0[n]==q[i+1])ok++;}}
  return ((S.nOld?(D)mv/S.nOld:0)+(S.nPairs?(D)(S.nPairs-ok)/S.nPairs:0)+(D)sw/(F*M))/3; }
 void fac(Sol&s,int f)const{ s.C[f]=run(f,ml[f][s.md[f]],s.seq[f]); s.A[f]=arr(f,s.C[f],s.seq[f].size()); }
 void eval(Sol&s)const{ D r[64]; rels(s,r); D sec; s.Cmax=assemble(r,sec,&s.critP,&s.queued); s.crit=-1; if(s.critP>=0){D b=-1;for(int f=0;f<F;f++)if(s.cnt[f][s.critP]&&s.A[f]>b){b=s.A[f];s.crit=f;}} s.SD=stab(s); s.Z=(1-S.omega)*s.Cmax/S.Cref+S.omega*s.SD; s.sec=sec/S.Cref; }
 Sol blank()const{ Sol s; s.seq.resize(F); s.md.assign(F,0); s.C.assign(F,0);s.A.assign(F,-1); s.cnt.assign(F,vector<short>(P,0)); for(int f=0;f<F;f++){for(auto&q:S.pre[f])s.cnt[f][I.prod[q.n]]++; for(int n:S.done[f])s.cnt[f][I.prod[n]]++; fac(s,f);} return s; }
 void add(Sol&s,int f,int pos,int n)const{ s.seq[f].insert(s.seq[f].begin()+pos,n); s.cnt[f][I.prod[n]]++; }
 // best insertion of n in factory f (Taillard acceleration, started from the frozen heads)
 mutable D e_[300][MM],q_[300][MM]; mutable int pairD=0;
 D bestIns(const Sol&s,int f,int n,int&pos,Rng*g=0)const{ const MV&v=ml[f][s.md[f]]; auto&sq=s.seq[f]; int k=sq.size(); D pe; heads(f,v,e_[0],pe);
  for(int i=0;i<k;i++){D c=0;for(int m=0;m<M;m++){c=max(c,e_[i][m])+pt(sq[i],m,v);e_[i+1][m]=c;}}
  for(int m=0;m<M;m++)q_[k][m]=0; for(int i=k-1;i>=0;i--){D c=0;for(int m=M-1;m>=0;m--){c=max(c,q_[i+1][m])+pt(sq[i],m,v);q_[i][m]=c;}}
  D b=INF;int ties=0,bd=-9; auto dl=[&](int i){ if(S.offline)return 0; int pv=i>0?sq[i-1]:-1,nx=i<k?sq[i]:-1; int d=0; if(pv>=0&&S.succ0[pv]==n)d++; if(nx>=0&&S.succ0[n]==nx)d++; if(pv>=0&&nx>=0&&S.succ0[pv]==nx)d--; return d;}; for(int i=0;i<=k;i++){D c=0,mk=0;for(int m=0;m<M;m++){c=max(c,e_[i][m])+pt(n,m,v);mk=max(mk,c+q_[i][m]);} if(mk<b-1e-9){b=mk;pos=i;ties=1;bd=dl(i);}else if(mk<b+1e-9){int d=dl(i); if(d>bd){bd=d;pos=i;ties=1;}else if(d==bd&&g){ties++; if(g->u()*ties<1)pos=i;}}} pairD=bd; return max(b,pe); }
 // search objective if factory f would finish at C with n added
 D objIf(const Sol&s,int f,D C,int n,int pd=0)const{ D r[64]; int sp=I.prod[n]; D a=arr(f,C,1); for(int q=0;q<P;q++)r[q]=rel[q]>0?rel[q]:-1; for(int h=0;h<F;h++){D A=h==f?a:s.A[h]; if(A<0)continue; for(int q=0;q<P;q++)if(s.cnt[h][q]||(h==f&&q==sp))r[q]=max(r[q],A);} D sec; D c=assemble(r,sec); D z=(1-S.omega)*c/S.Cref+0.01*sec/S.Cref; if(!S.offline&&S.as0[n]>=0&&S.as0[n]!=f)z+=S.omega/3/max(1,S.nOld); if(!S.offline)z-=S.omega/3*pd/max(1,S.nPairs); return z; }
};

// ---------- destroy / repair ----------
struct Ops{ Prob&P; Rng&g; int F; Ops(Prob&p,Rng&r):P(p),g(r),F(p.F){}
 void take(Sol&s,int f,int i,vector<int>&pool){int n=s.seq[f][i]; s.seq[f].erase(s.seq[f].begin()+i); s.cnt[f][P.I.prod[n]]--; pool.push_back(n);}
 int rf(Sol&s){int c=0,b=-1; for(int f=0;f<F;f++)if(s.seq[f].size()){c++; if(g.u()*c<1)b=f;} return b;}
 void destroy(int o,Sol&s,int q,vector<int>&pool){ vector<char> dirty(F,0);
  if(o==0){ for(int k=0;k<q;k++){int tot=0;for(auto&x:s.seq)tot+=x.size(); if(!tot)break; int r=g.i(tot),f=0; while(r>=(int)s.seq[f].size()){r-=s.seq[f].size();f++;} take(s,f,r,pool);dirty[f]=1;} }
  else if(o==1){ int f=s.crit; if(f<0||s.seq[f].empty())f=rf(s); for(int k=0;k<q&&f>=0&&s.seq[f].size();k++){take(s,f,g.i(s.seq[f].size()),pool);dirty[f]=1;} }
  else if(o==2){ // worst: components whose removal shortens their factory most
   int f=s.crit; if(f<0||s.seq[f].empty()||g.u()<0.4)f=rf(s); for(int k=0;k<q&&f>=0&&s.seq[f].size();k++){ int b=0;D bv=INF; vector<int> t; int L=s.seq[f].size(); int tr=min(L,8); for(int z=0;z<tr;z++){int i=L<=8?z:g.i(L); t=s.seq[f];t.erase(t.begin()+i); D c=P.run(f,P.ml[f][s.md[f]],t); if(c<bv){bv=c;b=i;}} take(s,f,b,pool);dirty[f]=1;} }
  else if(o==3){ // scattered product: remove its components from the factories that hold fewest of them
   int sp=-1; if(s.critP>=0&&g.u()<0.5)sp=s.critP; else {int f=rf(s); if(f>=0)sp=P.I.prod[s.seq[f][g.i(s.seq[f].size())]];} vector<pair<int,int>> h; for(int f=0;f<F;f++)if(sp>=0&&s.cnt[f][sp]){int c=0;for(int n:s.seq[f])c+=P.I.prod[n]==sp; if(c)h.push_back({s.cnt[f][sp],f});} shuffle(h.begin(),h.end(),g.g); stable_sort(h.begin(),h.end(),[](auto&a,auto&b){return a.first<b.first;}); int k=0; for(auto&x:h){int f=x.second; for(int i=(int)s.seq[f].size()-1;i>=0&&k<q;i--)if(P.I.prod[s.seq[f][i]]==sp){take(s,f,i,pool);dirty[f]=1;k++;} if(k>=q)break;} }
  else if(o==4){ int f=rf(s); if(f>=0){int L=s.seq[f].size(),l=min(q,L),a=g.i(L-l+1); for(int k=0;k<l;k++){take(s,f,a,pool);dirty[f]=1;}} }
  else { // operating-mode removal
   int f=(s.crit>=0&&g.u()<0.5)?s.crit:g.i(F); if(P.ml[f].size()>1){ if(g.u()<0.5){int b=s.md[f];D bv=INF; for(int k=0;k<(int)P.ml[f].size();k++){if(k==s.md[f])continue; if(P.ml[f].size()>24&&g.u()>24.0/P.ml[f].size())continue; D c=P.run(f,P.ml[f][k],s.seq[f]); if(c<bv){bv=c;b=k;}} s.md[f]=b;} else s.md[f]=g.i(P.ml[f].size()); dirty[f]=1;}
   for(int k=0;k<q&&s.seq[f].size();k++){take(s,f,g.i(s.seq[f].size()),pool);dirty[f]=1;} }
  for(int f=0;f<F;f++)if(dirty[f])P.fac(s,f); }
 void place(Sol&s,int f,int pos,int n,D C){P.add(s,f,pos,n); s.C[f]=C; s.A[f]=P.arr(f,C,1);}
 void greedy(Sol&s,vector<int>&pool,int kind){ // 0 LPT greedy, 1 noise+random order, 2 consolidation
  if(kind==1)shuffle(pool.begin(),pool.end(),g.g); else sort(pool.begin(),pool.end(),[&](int a,int b){return P.pw[a]>P.pw[b];});
  for(int n:pool){ int sp=P.I.prod[n]; bool cons=false; if(kind==2){for(int f=0;f<F;f++)if(s.cnt[f][sp]&&P.I.w[n][f])cons=true;} D b=INF,bC=0;int bf=-1,bp=0; for(int f=0;f<F;f++){ if(!P.I.w[n][f]||(cons&&!s.cnt[f][sp]))continue; int pos=0; D C=P.bestIns(s,f,n,pos,&g); D z=P.objIf(s,f,C,n,P.pairD); if(kind==1)z+=0.02*(g.u()-0.5); if(z<b-1e-12){b=z;bf=f;bp=pos;bC=C;} } place(s,bf,bp,n,bC); } }
 void regret(Sol&s,vector<int> pool){ int L=pool.size(); vector<vector<D>> C(L,vector<D>(F,INF)); vector<vector<int>> ps(L,vector<int>(F,0)),pd(L,vector<int>(F,0)); for(int a=0;a<L;a++)for(int f=0;f<F;f++)if(P.I.w[pool[a]][f]){C[a][f]=P.bestIns(s,f,pool[a],ps[a][f],&g);pd[a][f]=P.pairD;}
  vector<char> u(L,0); for(int k=0;k<L;k++){ D br=-INF,bz=INF;int ba=-1,bf=-1; for(int a=0;a<L;a++)if(!u[a]){ D z1=INF,z2=INF;int f1=-1; for(int f=0;f<F;f++)if(C[a][f]<INF){D z=P.objIf(s,f,C[a][f],pool[a],pd[a][f]); if(z<z1){z2=z1;z1=z;f1=f;}else if(z<z2)z2=z;} D r=z2>=INF?1e6:z2-z1; if(r>br+1e-12||(r>br-1e-12&&z1<bz)){br=r;bz=z1;ba=a;bf=f1;} }
   u[ba]=1; place(s,bf,ps[ba][bf],pool[ba],C[ba][bf]); for(int a=0;a<L;a++)if(!u[a]&&P.I.w[pool[a]][bf]){C[a][bf]=P.bestIns(s,bf,pool[a],ps[a][bf],&g);pd[a][bf]=P.pairD;} } }
 void repair(int o,Sol&s,vector<int>&pool){ if(o==1)regret(s,pool); else greedy(s,pool,o==0?0:o==2?1:2); P.eval(s); } };

struct Par{ D t0=0.02,qmax=0.03; D lr=0.1,gam=0.6,eps=0.05; int fix=-1,pt=1,sz=0; D tb=0.02; };
static const int NR=6,NI=4,NP=24,NZ=3,NA=NP*NZ,NS=18;
struct QT{ D q[NS][NA]; long n=0; array<long,NA> use; QT(){memset(q,0,sizeof q);use.fill(0);} };
typedef chrono::steady_clock CK; static D since(CK::time_point a){return chrono::duration<D>(CK::now()-a).count();}

Sol construct(Prob&P,Rng&g){ Sol s=P.blank(); // fastest admissible mode vector by mean processing time, then NEH-type insertion
 for(int f=0;f<P.F;f++){D b=INF;for(int k=0;k<(int)P.ml[f].size();k++){D t=0;for(int n=0;n<P.N;n++)for(int m=0;m<P.M;m++)t+=P.pt(n,m,P.ml[f][k]); if(t<b-1e-9){b=t;s.md[f]=k;}} P.fac(s,f);} vector<int> pool=P.fr; Ops o(P,g); o.greedy(s,pool,0); P.eval(s); return s; }

// sel: 0 Q-learning, 1 roulette adaptive weights, 2 uniform
struct Trace{vector<pair<D,D>> h; long it=0;};
Sol alns(Prob&P,Sol s,D tl,Rng&g,int sel,QT&Q,const Par&pr,Trace*tr=0,long maxit=-1){
 Ops op(P,g); Sol best=s; int nf=P.fr.size(); auto t0=CK::now(); if(nf==0)return best; D wt[NR+NI]; fill(wt,wt+NR+NI,1.0); D sc[NR+NI]={0};int ct[NR+NI]={0}; long it=0,last=0; D el=0; D Ts=pr.t0*max(1e-9,s.g()),Te=Ts*0.01;
 auto stf=[&](const Sol&c){long k=it-last; int a=k<50?0:k<500?1:2; D fr=maxit>0?(D)it/maxit:el/tl; int b=fr<0.33?0:fr<0.67?1:2; return (a*3+b)*2+(c.queued?1:0);}; D opt[NP];int opn[NP];fill(opt,opt+NP,0.0);fill(opn,opn+NP,0); D allt=0;long alln=0; int NAe=pr.sz?NA:NP; int st=stf(s); int qhi=max(2,min(20,(int)ceil(pr.qmax*nf))); vector<int> pool;
 while(true){ if((it&7)==0)el=since(t0); if(maxit>0?it>=maxit:el>=tl)break; int a; if(sel==0){ if(pr.tb>0){D mx=-INF;for(int k=0;k<NAe;k++)mx=max(mx,Q.q[st][k]);D z=0;static thread_local D pw[NA];for(int k=0;k<NAe;k++)z+=pw[k]=exp((Q.q[st][k]-mx)/pr.tb);D u=g.u()*z;a=0;while(a<NAe-1&&(u-=pw[a])>=0)a++; if(g.u()<pr.eps)a=g.i(NAe);} else if(g.u()<pr.eps)a=g.i(NAe); else {a=0;int t=0;D b=-INF;for(int k=0;k<NAe;k++){if(Q.q[st][k]>b+1e-12){b=Q.q[st][k];a=k;t=1;}else if(Q.q[st][k]>b-1e-12){t++;if(g.u()*t<1)a=k;}}} }
  else if(sel==2)a=g.i(NP); else { auto rw=[&](int o,int n){D z=0;for(int k=0;k<n;k++)z+=wt[o+k]; D r=g.u()*z; for(int k=0;k<n;k++){r-=wt[o+k];if(r<0)return k;} return n-1;}; int r=rw(0,NR),i=rw(NR,NI); a=r*NI+i; }
  if(pr.fix>=0)a=pr.fix; int ap=a%NP,zc=a/NP; int r=ap/NI,i=ap%NI; auto c0=CK::now(); Sol c=s; pool.clear(); int q=1+g.i(qhi); if(sel==0&&pr.sz){int w=max(1,(qhi+2)/3); q=min(qhi,1+zc*w+g.i(w));} op.destroy(r,c,q,pool); op.repair(i,c,pool); D rew=0; D T=Ts*pow(Te/Ts,maxit>0?(D)it/maxit:min(1.0,el/tl)); D d=c.g()-s.g(); it++;
  if(c.Z<best.Z-1e-9||(c.Z<best.Z+1e-9&&c.g()<best.g()-1e-9)){ bool real=c.Z<best.Z-1e-9; best=c;s=c;rew=real?1.0:0.6;last=it; if(tr&&real)tr->h.push_back({since(t0),best.Cmax}); }
  else if(d<-1e-12){s=c;rew=0.4;} else if(g.u()<exp(-d/T)){rew=d>1e-12?0.1:0;s=c;}
  Q.use[a]++; Q.n++;
  if(sel==0&&pr.pt){D dt=since(c0); opt[ap]+=dt;opn[ap]++;allt+=dt;alln++; D rel=(dt+1e-9)/(allt/alln+1e-9); rew=rew/max(0.25,min(4.0,rel));}
  if(sel==0){int s2=stf(s); D mx=-INF;for(int k=0;k<NAe;k++)mx=max(mx,Q.q[s2][k]); Q.q[st][a]+=pr.lr*(rew+pr.gam*mx-Q.q[st][a]); st=s2;}
  else if(sel==1){sc[r]+=rew;ct[r]++;sc[NR+i]+=rew;ct[NR+i]++; if(it%100==0)for(int k=0;k<NR+NI;k++){if(ct[k])wt[k]=max(0.05,0.8*wt[k]+0.2*10*sc[k]/ct[k]); sc[k]=0;ct[k]=0;}} }
 if(tr)tr->it=it; return best; }

// ---------- benchmarks ----------
void rebuild(Prob&P,Sol&s,const vector<int>&base,const vector<int>&as){ for(int f=0;f<P.F;f++){for(int n:s.seq[f])s.cnt[f][P.I.prod[n]]--; s.seq[f].clear();} for(int n:base)P.add(s,as[n],s.seq[as[n]].size(),n); for(int f=0;f<P.F;f++)P.fac(s,f); P.eval(s); }
Sol sa_am(Prob&P,Sol s0,D tl,Rng&g,Trace*tr,bool orig,D tf){ // adaptive-memory SA with 13 operators (Fathollahi-Fard & Averbakh)
 struct X{vector<int> b,as;Sol s;}; X c; c.s=s0; c.as.assign(P.N,-1); for(int f=0;f<P.F;f++)for(int n:s0.seq[f]){c.b.push_back(n);c.as[n]=f;} shuffle(c.b.begin(),c.b.end(),g.g); {vector<size_t> ix(P.F,0); for(auto&n:c.b){int f=c.as[n]; n=s0.seq[f][ix[f]++];}}
 Sol best=s0; int L=c.b.size(); if(!L)return best; D w[13];fill(w,w+13,1.0); D T=orig?20000:tf*s0.g(),T00=T; D el=0; auto t0=CK::now(); long it=0; auto ra=[&](int n){int f;do f=g.i(P.F);while(!P.I.w[n][f]);return f;};
 while(true){ if((it&15)==0)el=since(t0); if(el>=tl)break; D z=0;for(D x:w)z+=x; D r=g.u()*z;int o=0; while(o<12&&(r-=w[o])>=0)o++; X x=c; int i=g.i(L),j=g.i(L),f=g.i(P.F); auto rm=[&](int f){x.s.md[f]=g.i(P.ml[f].size());};
  auto sw=[&](){int a=x.b[i],b=x.b[j]; if(P.I.w[a][x.as[b]]&&P.I.w[b][x.as[a]])swap(x.as[a],x.as[b]);};
  switch(o){case 0:rm(f);break;case 1:sw();break;case 2:swap(x.b[i],x.b[j]);break;case 3:rm(f);sw();swap(x.b[i],x.b[j]);break;case 4:if(i>j)swap(i,j);reverse(x.b.begin()+i,x.b.begin()+j+1);break;case 5:{int n=x.b[i];x.b.erase(x.b.begin()+i);x.b.insert(x.b.begin()+j,n);}break;
   case 6:for(int h=0;h<P.F;h++)rm(h);break;case 7:for(int n:x.b)x.as[n]=ra(n);break;case 8:shuffle(x.b.begin(),x.b.end(),g.g);break;case 9:for(int h=0;h<P.F;h++)rm(h);for(int n:x.b)x.as[n]=ra(n);shuffle(x.b.begin(),x.b.end(),g.g);break;
   case 10:{int a=max_element(x.s.A.begin(),x.s.A.end())-x.s.A.begin(); if(x.s.seq[a].size()){int n=x.s.seq[a][g.i(x.s.seq[a].size())];int b=-1;for(int h=0;h<P.F;h++)if(P.I.w[n][h]&&h!=a&&(b<0||x.s.A[h]<x.s.A[b]))b=h; if(b>=0)x.as[n]=b;}}break;case 11:rm(f);break;case 12:{x.as[x.b[i]]=ra(x.b[i]); if(g.u()<.5)x.as[x.b[j]]=ra(x.b[j]);}break;}
  rebuild(P,x.s,x.b,x.as); it++; D de; if(x.s.Z<best.Z-1e-9){best=x.s;c=x;de=.4; if(tr)tr->h.push_back({since(t0),best.Cmax});} else if(orig?g.u()<=exp(-(x.s.Z-best.Z)*P.S.Cref/max(T,1e-300)):g.u()<=exp(-(x.s.g()-c.s.g())/T)){c=x;de=.3;} else de=.3; w[o]+=de*g.u(); T=orig?T*0.8:T00*pow(0.01,min(1.0,el/tl)); }
 if(tr)tr->it=it; return best; }
bool lsIns(Prob&P,Sol&s,Rng&g,CK::time_point t0,D tl){ bool any=false; vector<int> o=P.fr; shuffle(o.begin(),o.end(),g.g); Ops op(P,g); for(int n:o){ if(since(t0)>=tl)break; Sol c=s; vector<int> pool; for(int f=0;f<P.F;f++)for(size_t i=0;i<c.seq[f].size();i++)if(c.seq[f][i]==n){op.take(c,f,i,pool);P.fac(c,f);goto ok;} ok: op.greedy(c,pool,0); P.eval(c); if(c.g()<s.g()-1e-9){s=c;any=true;} } return any; }
void lsMode(Prob&P,Sol&s){ for(int f=0;f<P.F;f++){Sol b=s; for(int k=0;k<(int)P.ml[f].size()&&k<64;k++){Sol c=s;c.md[f]=k;P.fac(c,f);P.eval(c);if(c.g()<b.g()-1e-9)b=c;} s=b;} }
Sol ig(Prob&P,Sol s,D tl,Rng&g,Trace*tr,D tf){ // iterated greedy: d=4, constant temperature, insertion local search
 auto t0=CK::now(); Sol best=s; Ops op(P,g); long it=0; D T=tf*s.g(); if(P.fr.empty())return best; while(since(t0)<tl){ Sol c=s; vector<int> pool; op.destroy(it%10==9?5:0,c,4,pool); op.greedy(c,pool,0); P.eval(c); lsIns(P,c,g,t0,tl); if(c.g()<s.g()-1e-12||g.u()<exp(-(c.g()-s.g())/T))s=c; if(c.Z<best.Z-1e-9){best=c; if(tr)tr->h.push_back({since(t0),best.Cmax});} it++; } if(tr)tr->it=it; return best; }
Sol vns(Prob&P,Sol s,D tl,Rng&g,Trace*tr=0){ auto t0=CK::now(); Sol best=s; long it=0; int k=1; if(P.fr.empty())return best; while(since(t0)<tl){ Sol c=s; for(int h=0;h<k;h++){ int f=0,n; do f=g.i(P.F);while(c.seq[f].empty()); int i=g.i(c.seq[f].size()); n=c.seq[f][i]; c.seq[f].erase(c.seq[f].begin()+i);c.cnt[f][P.I.prod[n]]--; int z;do z=g.i(P.F);while(!P.I.w[n][z]); P.add(c,z,g.i(c.seq[z].size()+1),n);} if(k==4)c.md[g.i(P.F)]=0; for(int f=0;f<P.F;f++)P.fac(c,f); P.eval(c); while(lsIns(P,c,g,t0,tl)&&since(t0)<tl); if(k>=3)lsMode(P,c); if(c.g()<s.g()-1e-9){s=c;k=1;}else k=k%5+1; if(s.Z<best.Z-1e-9){best=s; if(tr)tr->h.push_back({since(t0),best.Cmax});} it++; } if(tr)tr->it=it; return best; }

Sol dispatch(const string&al,Prob&P,Sol s,D tl,Rng&g,QT&Q,const Par&pr,Trace*tr=0){ if(al=="RL")return alns(P,s,tl,g,0,Q,pr,tr); if(al=="RLC"){QT z;Sol r=alns(P,s,tl,g,0,z,pr,tr);for(int a=0;a<NA;a++)Q.use[a]+=z.use[a];return r;} if(al=="RW")return alns(P,s,tl,g,1,Q,pr,tr); if(al=="UN")return alns(P,s,tl,g,2,Q,pr,tr); if(al=="SA")return sa_am(P,s,tl,g,tr,false,pr.t0); if(al=="SAO")return sa_am(P,s,tl,g,tr,true,pr.t0); if(al=="IG")return ig(P,s,tl,g,tr,pr.t0); if(al=="VNS")return vns(P,s,tl,g,tr); cerr<<"alg?\n";exit(4); }

State init(Inst&I){ State S; S.R.assign(I.F,vector<D>(I.M,0)); S.pre.resize(I.F);S.done.resize(I.F);S.doneMax.assign(I.F,0);MV z;z.fill(0);S.cur.assign(I.F,z);S.uC.assign(I.F,0);S.uE=S.uC;S.al=I.al;S.asmd.assign(I.S,0);S.freec.assign(I.N,1);S.as0.assign(I.N,-1);S.succ0=S.as0; return S; }
D lowerBound(Inst&I,Prob&P){ int M=I.M; vector<vector<D>> pm(I.N,vector<D>(M,INF)); for(int n=0;n<I.N;n++)for(int m=0;m<M;m++)for(auto&v:P.ml[0])pm[n][m]=min(pm[n][m],I.p[n][m][v[m]]);
 // fluid bound on the time by which K products can all be released, over the K smallest machine loads
 vector<D> hd(M,INF),tlv(M,INF); vector<vector<D>> W(M,vector<D>(I.S,0)); D one=0; vector<D> pr(I.S,0); for(int n=0;n<I.N;n++){D z=0,a=INF;for(int m=0;m<M;m++){D x=0,y=0;for(int j=0;j<m;j++)x+=pm[n][j];for(int j=m+1;j<M;j++)y+=pm[n][j];hd[m]=min(hd[m],x);tlv[m]=min(tlv[m],y);W[m][I.prod[n]]+=pm[n][m];z+=pm[n][m];} for(int f=0;f<I.F;f++)if(I.w[n][f])a=min(a,I.al[f]); pr[I.prod[n]]=max(pr[I.prod[n]],z+a);} (void)one;
 for(auto&x:W)sort(x.begin(),x.end()); sort(pr.begin(),pr.end()); vector<D> pb=I.pb; sort(pb.begin(),pb.end()); D LB=0; for(int K=1;K<=I.S;K++){ D t=pr[K-1]; for(int m=0;m<M;m++){D w=0;for(int k=0;k<K;k++)w+=W[m][k]; D lo=0,hi=1e5;for(int k=0;k<80;k++){D x=(lo+hi)/2,c=0;for(D a:I.al)c+=max(0.0,x-a-hd[m]-tlv[m]);if(c>=w)hi=x;else lo=x;} t=max(t,hi);} D q=0;for(int k=0;k<=I.S-K;k++)q+=pb[k]; LB=max(LB,t+q);} return LB; }

// ---------- events ----------
struct Ev{ int type; D t; int f=-1,m=-1; D dur=0; int np=0; vector<vector<vector<D>>> p; vector<vector<int>> w; D pb=0; }; // 0 breakdown,1 order,2 delay
vector<Ev> readEv(const string&fn,int M,int T,int F){ ifstream in(fn); int k;in>>k;vector<Ev> v(k);for(auto&e:v){in>>e.type>>e.t; if(e.type==0)in>>e.f>>e.m>>e.dur; else if(e.type==2)in>>e.f>>e.dur; else{in>>e.np>>e.pb;e.p.assign(e.np,vector<vector<D>>(M,vector<D>(T)));e.w.assign(e.np,vector<int>(F));for(int i=0;i<e.np;i++){for(auto&a:e.p[i])for(auto&b:a)in>>b;for(auto&a:e.w[i])in>>a;}}} return v; }

struct Sim{ Inst I; State S; Sol cur; // current plan
 bool log=false; ofstream lg;
 vector<array<D,2>> asmT; 
 struct Op{int n,m;D s,e;}; 
 vector<Op> plan(Prob&P,int f){ vector<Op> o; const MV&v=P.ml[f][cur.md[f]]; int M=I.M; vector<D> H(M);for(int m=0;m<M;m++)H[m]=max(S.R[f][m],S.tau); for(auto&q:S.pre[f]){D c=q.e;for(int m=q.j;m<M;m++){D s=max(c,H[m]);c=s+P.pt(q.n,m,v);H[m]=c;o.push_back({q.n,m,s,c});}} for(int n:cur.seq[f]){D c=0;for(int m=0;m<M;m++){D s=max(c,H[m]);c=s+P.pt(n,m,v);H[m]=c;o.push_back({n,m,s,c});}} return o; }
 // advance the shop floor from S.tau to t; (bf,bm) is a machine that fails at t (or -1)
 void advance(D t,int bf,int bm,D rep){ Prob P(I,S); D r[64]; P.rels(cur,r); State X=S; X.tau=t; X.offline=false;
  // assembly stage
  {vector<int> o;for(int s=0;s<I.S;s++)if(!S.asmd[s]&&r[s]>=0)o.push_back(s); stable_sort(o.begin(),o.end(),[&](int a,int b){return r[a]<r[b];}); D b=S.bAsm; for(int s:o){D st=max(b,r[s]); if(st<t){X.asmd[s]=1;b=st+I.pb[s];X.bAsm=b; if(log)lg<<"A "<<s<<" "<<st<<" "<<b<<"\n";} else break;}}
  for(int f=0;f<I.F;f++){ auto ops=plan(P,f); map<int,Pre> pr; for(auto&q:S.pre[f])pr[q.n]=q; vector<int> order; for(auto&q:S.pre[f])order.push_back(q.n); for(int n:cur.seq[f])order.push_back(n);
   if(P.ml[f][cur.md[f]]!=S.cur[f]||S.offline){ if(!S.offline)for(int m=0;m<I.M;m++){int a=P.ml[f][cur.md[f]][m]; if(a!=S.cur[f][m]){X.uC[f]+=I.cost[m][a];X.uE[f]+=I.en[m][a];}} X.cur[f]=P.ml[f][cur.md[f]]; }
   D L=S.doneMax[f]; bool allDone=true; for(int n:order){D e=pr.count(n)?pr[n].e:0; for(auto&o:ops)if(o.n==n)e=o.e; L=max(L,e);} L=max(L,S.tau); if(L>t)allDone=false; bool opn=order.size()||S.done[f].size();
   X.pre[f].clear(); vector<int> fs;
   for(int n:order){ bool was=pr.count(n); int j=was?pr[n].j:0; D e=was?pr[n].e:0,pe=was?pr[n].pe:0; bool started=was;
     if(was&&f==bf&&j-1==bm&&e>t+1e-9){ // operation already in process at the previous epoch is interrupted now
      if(log)lg<<"X "<<f<<" "<<n<<" "<<bm<<"\n"; X.R[f][bm]=0; X.freec[n]=0; X.pre[f].push_back({n,j-1,pe,0}); continue; } for(auto&o:ops)if(o.n==n&&o.m==j&&j<I.M){ if(o.s<t-1e-9){ started=true; if(f==bf&&o.m==bm&&o.e>t+1e-9){ if(log)lg<<"I "<<f<<" "<<n<<" "<<o.m<<" "<<o.s<<" "<<t<<"\n"; break;} pe=e;e=o.e;j++;X.R[f][o.m]=max(X.R[f][o.m],o.e); if(log)lg<<"O "<<f<<" "<<n<<" "<<o.m<<" "<<o.s<<" "<<o.e<<" "<<(int)P.ml[f][cur.md[f]][o.m]<<"\n"; } else break; }
    if(!started){fs.push_back(n);X.as0[n]=f;} else {X.freec[n]=0; if(j==I.M&&e<=t+1e-9){X.done[f].push_back(n);X.doneMax[f]=max(X.doneMax[f],e);} else X.pre[f].push_back({n,j,e,pe});} }
   if(opn&&allDone){ Ship sh;sh.f=f;sh.dep=L;sh.arr=L+S.al[f];sh.comps=X.done[f]; if(log){lg<<"S "<<f<<" "<<L<<" "<<sh.arr<<" "<<sh.comps.size();for(int n:sh.comps)lg<<" "<<n;lg<<"\n";} X.ships.push_back(sh); X.done[f].clear();X.doneMax[f]=0; }
   cur.seq[f]=fs; }
  if(bf>=0)X.R[bf][bm]=max(X.R[bf][bm],t+rep); S=X;
  fill(S.succ0.begin(),S.succ0.end(),-1);S.nOld=0;S.nPairs=0;for(auto&q:cur.seq)for(size_t i=0;i<q.size();i++){S.nOld++;if(i+1<q.size()){S.succ0[q[i]]=q[i+1];S.nPairs++;}} }
 void newOrder(const Ev&e){ int s=I.S++; I.pb.push_back(e.pb);S.asmd.push_back(0); for(int i=0;i<e.np;i++){I.p.push_back(e.p[i]);I.w.push_back(e.w[i]);I.prod.push_back(s);I.N++;S.freec.push_back(1);S.as0.push_back(-1);S.succ0.push_back(-1);} }
 // right-shift repair: keep factories, order and modes; new components are appended
 Sol rightShift(Prob&P,int firstNew){ Sol s=P.blank(); for(int f=0;f<I.F;f++){ for(int n:cur.seq[f])P.add(s,f,s.seq[f].size(),n); P.fac(s,f);} for(int n=firstNew;n<I.N;n++){D b=INF,bC=0;int bf=-1;for(int f=0;f<I.F;f++)if(I.w[n][f]){auto q=s.seq[f];q.push_back(n);D C=P.run(f,P.ml[f][s.md[f]],q);D z=P.objIf(s,f,C,n);if(z<b-1e-12){b=z;bf=f;bC=C;}} P.add(s,bf,s.seq[bf].size(),n);s.C[bf]=bC;s.A[bf]=P.arr(bf,bC,1);} P.eval(s); return s; }
};
void dumpState(ostream&o,Sim&M,Prob&P,const Sol&rs,const Sol&b){ auto&I=M.I;auto&S=M.S; o<<setprecision(12)<<"{\"tau\":"<<S.tau<<",\"rs\":"<<rs.Z<<",\"rsC\":"<<rs.Cmax<<",\"Z\":"<<b.Z<<",\"C\":"<<b.Cmax<<",\"SD\":"<<b.SD<<",\"omega\":"<<S.omega<<",\"Cref\":"<<S.Cref<<",\"resv\":"<<S.resv<<",\"bAsm\":"<<S.bAsm;
 auto vd=[&](const char*k,auto&v){o<<",\""<<k<<"\":[";for(size_t i=0;i<v.size();i++)o<<(i?",":"")<<(D)v[i];o<<"]";}; vd("al",S.al);vd("uC",S.uC);vd("uE",S.uE);vd("doneMax",S.doneMax);vd("free",S.freec);vd("as0",S.as0);vd("succ0",S.succ0);vd("asmd",S.asmd);vd("prod",I.prod);vd("pb",I.pb);vector<D> rel=P.rel;vd("rel",rel);
 o<<",\"R\":[";for(int f=0;f<I.F;f++){o<<(f?",[":"[");for(int m=0;m<I.M;m++)o<<(m?",":"")<<S.R[f][m];o<<"]";} o<<"],\"cur\":[";for(int f=0;f<I.F;f++){o<<(f?",[":"[");for(int m=0;m<I.M;m++)o<<(m?",":"")<<(int)S.cur[f][m];o<<"]";} o<<"],\"pre\":[";for(int f=0;f<I.F;f++){o<<(f?",[":"[");for(size_t k=0;k<S.pre[f].size();k++)o<<(k?",":"")<<"["<<S.pre[f][k].n<<","<<S.pre[f][k].j<<","<<S.pre[f][k].e<<"]";o<<"]";} o<<"],\"done\":[";for(int f=0;f<I.F;f++){o<<(f?",[":"[");for(size_t k=0;k<S.done[f].size();k++)o<<(k?",":"")<<S.done[f][k];o<<"]";}
 o<<"],\"p\":[";for(int n=0;n<I.N;n++){o<<(n?",[":"[");for(int m=0;m<I.M;m++){o<<(m?",[":"[");for(int t=0;t<I.T;t++)o<<(t?",":"")<<I.p[n][m][t];o<<"]";}o<<"]";} o<<"],\"w\":[";for(int n=0;n<I.N;n++){o<<(n?",[":"[");for(int f=0;f<I.F;f++)o<<(f?",":"")<<I.w[n][f];o<<"]";} o<<"]}\n"; }

string solStr(Prob&P,const Sol&s){ ostringstream o; for(int f=0;f<P.F;f++){o<<(f?"|":"");for(int m=0;m<P.M;m++)o<<(int)P.ml[f][s.md[f]][m];o<<":";for(size_t i=0;i<s.seq[f].size();i++)o<<(i?" ":"")<<s.seq[f][i];} return o.str(); }

int main(int c,char**v){ // reads job lines from stdin
 string line; cout<<setprecision(10); while(getline(cin,line)){ if(line.empty())continue; istringstream L(line); map<string,string> a; string k; while(L>>k){auto e=k.find('=');a[k.substr(0,e)]=k.substr(e+1);} auto G=[&](const char*q,const char*d){return a.count(q)?a[q]:string(d);}; auto Gd=[&](const char*q,const char*d){return stod(G(q,d));};
  Sim M; M.I.read(G("inst","")); Rng g(stoull(G("seed","1"))*7919+13); string al0=G("alg","RL"); Par pr; pr.t0=Gd("t0",(al0=="SA"?"0.001":al0=="IG"?"0.003":"0.02"));pr.qmax=Gd("qmax","0.03");pr.lr=Gd("lr","0.1");pr.gam=Gd("gam","0.6");pr.eps=Gd("eps","0.05"); pr.fix=(int)Gd("fix","-1");pr.pt=(int)Gd("pt","1");pr.sz=(int)Gd("sz","0");pr.tb=Gd("tb","0.02"); string al=G("alg","RL"); D tl=Gd("tl","1"); M.S=init(M.I); QT Q; string id=G("id","0");
  if(G("job","off")=="off"){ Prob P(M.I,M.S); Sol s=construct(P,g); M.S.Cref=s.Cmax; P.eval(s); D c0=s.Cmax; Trace tr; auto t0=CK::now(); Sol b=dispatch(al,P,s,tl,g,Q,pr,&tr); D el=since(t0); cout<<id<<","<<al<<","<<G("seed","1")<<","<<c0<<","<<b.Cmax<<","<<lowerBound(M.I,P)<<","<<el<<","<<tr.it<<","<<(tr.h.size()?tr.h.back().first:0); if(a.count("full")){cout<<","<<solStr(P,b)<<",";for(size_t i=0;i<tr.h.size();i++)cout<<(i?";":"")<<tr.h[i].first<<":"<<tr.h[i].second;} if(a.count("ops")){cout<<",";for(int i=0;i<NA;i++)cout<<(i?";":"")<<Q.use[i];} cout<<"\n"<<flush; continue; }
  // online simulation. pol: RS, ER, SER, CR
  string pol=G("pol","ER"); D ton=Gd("ton","0.5"),kap=Gd("kap","0.01"); auto ev=readEv(G("ev",""),M.I.M,M.I.T,M.I.F); if(a.count("log")){M.log=true;M.lg.open(a["log"]);M.lg<<setprecision(12);} ofstream ds; if(a.count("dump"))ds.open(a["dump"]);
  // baseline: common to all online methods (same seed); the Q-table learned here is the offline knowledge
  { Prob P(M.I,M.S); Sol s=construct(P,g); M.S.Cref=s.Cmax; P.eval(s); if(a.count("base")){ // externally fixed baseline schedule
      ifstream in(a["base"]); int F2;in>>F2; Sol b=P.blank(); for(int f=0;f<F2;f++){string md;int n;in>>md>>n; for(size_t q=0;q<P.ml[f].size();q++){bool ok=true;for(int m=0;m<P.M;m++)if(P.ml[f][q][m]!=md[m]-'0')ok=false;if(ok)b.md[f]=q;} while(n--){int x;in>>x;P.add(b,f,b.seq[f].size(),x);}P.fac(b,f);} P.eval(b); M.cur=b; string qf=G("qt",""); if(qf.size()){ifstream qi(qf);for(auto&r:Q.q)for(D&x:r)qi>>x;} }
    else { M.cur=alns(P,s,tl,g,0,Q,pr); } if(a.count("saveq")){ofstream qo(a["saveq"]);qo<<setprecision(12);for(auto&r:Q.q){for(D x:r)qo<<x<<" ";qo<<"\n";}} if(a.count("saveb")){ofstream o(a["saveb"]);o<<P.F<<"\n";for(int f=0;f<P.F;f++){for(int m=0;m<P.M;m++)o<<(int)P.ml[f][M.cur.md[f]][m];o<<" "<<M.cur.seq[f].size();for(int n:M.cur.seq[f])o<<" "<<n;o<<"\n";}} }
  D C0=M.cur.Cmax; M.S.Cref=C0; Rng g2(stoull(G("seed","1"))*104729+7); if(a.count("ot0"))pr.t0=Gd("ot0","0"); if(a.count("oq"))pr.qmax=Gd("oq","0"); int nev=0,nres=0; D cpu=0,mxc=0,sSD=0; int mvT=0,swT=0; int nb=0,no=0,nd=0; D proj=C0; size_t ie=0; D omega=Gd("omega","0.1"),resv=Gd("resv","0.25"); D tcr=0; int fin=0;
  while(true){ // next trigger
   D te=ie<ev.size()?ev[ie].t:INF; bool isEv=true; D t=te; if(pol=="CR"){ Prob P(M.I,M.S); D nx=INF; for(int f=0;f<M.I.F;f++)for(auto&o:M.plan(P,f))if(o.m==M.I.M-1&&o.e>M.S.tau+1e-6)nx=min(nx,o.e); if(nx<te-1e-9&&nx<INF){t=nx;isEv=false;} }
   if(t>=INF)break; int first=M.I.N; bool rel=true; if(isEv){Ev&e=ev[ie++]; if(e.t>=proj&&e.type!=1)continue; if(e.type==0){ // relevant only while the machine still has work
      Prob P(M.I,M.S); D le=0; for(auto&o:M.plan(P,e.f))if(o.m==e.m)le=max(le,o.e); for(auto&q:M.S.pre[e.f])if(q.j-1==e.m)le=max(le,q.e); if(le<=e.t)rel=false; } 
     if(e.type==2){ bool any=false; for(auto&s:M.S.ships)if(s.f==e.f&&s.arr>e.t)any=true; Prob P(M.I,M.S); if(P.open(e.f,M.cur.seq[e.f].size())&&M.cur.A[e.f]>e.t)any=true; if(!any)rel=false; }
     if(!rel){ continue; }
     M.advance(e.t,e.type==0?e.f:-1,e.m,e.dur); if(M.log)M.lg<<"E "<<e.type<<" "<<e.t<<" "<<e.f<<" "<<e.m<<" "<<e.dur<<"\n"; nev++; if(e.type==0)nb++; if(e.type==1){no++;M.newOrder(e);} if(e.type==2){nd++; M.S.al[e.f]+=e.dur; for(auto&s:M.S.ships)if(s.f==e.f&&s.arr>e.t){s.arr+=e.dur; if(M.log)M.lg<<"D "<<e.f<<" "<<s.dep<<" "<<s.arr<<"\n";}} }
   else M.advance(t,-1,-1,0);
   M.S.offline=false;M.S.omega=omega;M.S.resv=resv; Prob P(M.I,M.S); // mode index 0 of every factory list is 'no change'
   auto t0=CK::now(); Sol rs=M.rightShift(P,first); Sol b=rs; bool go=pol=="ER"||pol=="CR"||(pol=="SER"&&(rs.Cmax-proj)/proj>kap); if(pol=="RS")go=false; if(go){ b=dispatch(al,P,rs,ton,g2,Q,pr); nres++; if(a.count("cmp")){ cout<<"@"<<id<<","<<M.S.tau<<","<<P.fr.size()<<","<<rs.Z<<","<<rs.Cmax<<","<<al<<":"<<b.Z<<":"<<b.Cmax<<":"<<b.SD; string q;istringstream cs(a["cmp"]); while(getline(cs,q,'/')){string nm=q; Par p2=pr;p2.t0=q=="SA"?0.001:q=="IG"?0.003:0.02; {istringstream qs(q);string x;vector<string> v;while(getline(qs,x,'_'))v.push_back(x); nm=v[0]; if(v.size()>1)p2.t0=stod(v[1]); if(v.size()>2)p2.qmax=stod(v[2]); if(v.size()>3)p2.tb=stod(v[3]);} QT z; Sol o=dispatch(nm,P,rs,ton,g2,z,p2); cout<<","<<q<<":"<<o.Z<<":"<<o.Cmax<<":"<<o.SD;} cout<<"\n"; } } D el=since(t0); cpu+=el; mxc=max(mxc,el);
   if(ds.is_open()&&isEv)dumpState(ds,M,P,rs,b); sSD+=b.SD; for(int f=0;f<M.I.F;f++){swT+=P.nsw[f][b.md[f]];for(int n:b.seq[f])if(M.S.as0[n]>=0&&M.S.as0[n]!=f)mvT++;} M.cur=b; proj=b.Cmax; if(a.count("steps"))cout<<"#"<<id<<","<<M.S.tau<<","<<(isEv?ev[ie-1].type:9)<<","<<rs.Cmax<<","<<b.Cmax<<","<<b.SD<<","<<solStr(P,b)<<"\n"; }
  if(M.log){ M.advance(1e7,-1,-1,0); M.lg<<"C "<<proj<<"\n"; }
  cout<<id<<","<<al<<","<<pol<<","<<G("seed","1")<<","<<C0<<","<<proj<<","<<nev<<","<<nb<<","<<no<<","<<nd<<","<<nres<<","<<cpu<<","<<mxc<<","<<(nev?sSD/max(1,(pol=="CR"?nres:nev)):0)<<","<<mvT<<","<<swT<<"\n"<<flush; }
}
