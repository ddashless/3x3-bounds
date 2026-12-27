// ./marktest words                       : checks planwords.txt against plan.txt and singlewords.txt against logs/atm-single.log
// ./marktest group PER CTRL SEED i j ..  : plan lines i j .. : runs the K=3 bitmap steps of clq, stops at 12, 13 and 14 turns
// ./marktest single PER 0 SEED i j ..    : lines i j .. of singlewords.txt : runs the bitmap steps of one.cpp, stops at every level up to 15
// At each level n it picks PER random positions that are marked at n and not at the level before, and finds an explicit
// solution X A W = B with |W| <= n from a listed member. Output: marks_<mode>_<n>.txt in the format of sample.txt. "open" would mean a false mark.
// CTRL positions not marked at 12 are searched the same way, to show that the search does not solve everything.
#include "cl3w.h"
static vector<int> Hm;static int distk(u64 k){int fs=k/2187;return (int)(ET[(u64)fsc[fs]*2187+tws[fss[fs]][k%2187]].w[2]>>26);}
static u64 lidx(const CB&x){return leafidx(root(x).p);}static bool bit(const u8*a,u64 i){return a[i>>3]>>(i&7)&1;}
static int hd(u64 i){u64 h=hh(i);while(HTB[h]!=~0ull&&HTB[h]>>3!=i)h=(h+1)&HTM_;return HTB[h]==~0ull?99:(int)(HTB[h]&7);}
struct Word{int ax;vector<int> w;};
static vector<Word> rd(const char*fn,vector<u64>*ids=nullptr){vector<Word> r;ifstream f(fn);string l;while(getline(f,l)){istringstream s(l);u64 i;int ax,n;s>>i>>ax>>n;vector<int> w;while(n--){int x,a,b;s>>x>>a>>b;w.push_back(x*15+a*4+b-1);}if(!s)abort();r.push_back({ax,w});if(ids)ids->push_back(i);}return r;}
static CB prod(const vector<int>&w){CB x=idc();for(int m:w)x=mulc(x,AX[m].m);return x;}
struct Solver{vector<u8> ok{0};Pos P{7,&ok};
  bool can(const CB&z,int r,int SB){if(distk(coord(z))>r)return false;ok[0]=0;P.SB=SB;Node n=root(z);PN q;q.p=n.p;q.fs=n.fs;q.t=n.t;q.id=0;q.last=45;P.run(&q,1,r);P.flush();return ok[0];}
  void inside(CB y,vector<int>&w){int d=hd(lidx(y));while(d)for(int m:Hm){CB q=mulc(y,AX[m].m);if(hd(lidx(q))<d){w.push_back(m);y=q;d=hd(lidx(q));break;}}}
  vector<int> word(CB z,int r,int SB){vector<int> w;for(;r>1;r--){int m=0;for(;m<45;m++)if(can(mulc(z,AX[m].m),r-1,SB))break;if(m==45)abort();w.push_back(m);z=mulc(z,AX[m].m);}
    for(int m=0;m<45;m++){CB q=mulc(z,AX[m].m);if(!distk(coord(q))&&hd(lidx(q))<=SB){w.push_back(m);inside(q,w);return w;}}abort();}
  // a W of at most n turns with y W = b for a listed member y; the first r turns (seen from either end, on any axis) reach the subgroup
  // d=0 alone is complete for true marks: every mark comes from at most 12 turns that enter the subgroup, then at most 7 inside it. The other d only save time.
  bool solve(const vector<CB>&Y,const CB&b,int n,int&who,vector<int>&W){for(int r=1;r<=min(n,12);r++)for(int d=0;d<(r<12?6:1);d++)for(who=0;who<(int)Y.size();who++){int c=d%3,inv=d>=3,SB=min(7,n-r);CB p=mulc(invc(Y[who]),b),z=conj3(inv?p:invc(p),c);
      if(!can(z,r,SB))continue;W.clear();for(int m:word(z,r,SB)){int q=0;while(mvc[c][q]!=m)q++;W.push_back(q);}
      if(inv){reverse(W.begin(),W.end());for(int&m:W)m=AX[m].ax*15+((4-AX[m].a)&3)*4+((4-AX[m].b)&3)-1;}return true;}return false;}};
static u64 seed;static map<string,array<u64,3>> tot;
// PER random positions that are marked in cur and not in prev (want=true), or not marked in cur (want=false)
static void probe(const string&mode,const u8*cur,const u8*prev,int n,int PER,const vector<CB>&Y,const vector<int>&YA,const vector<int>&X,bool want=true){
  u64 pc=0,pp=0;
  #pragma omp parallel for reduction(+:pc,pp)
  for(u64 k=0;k<NB/8;k++){u64 a=((const u64*)cur)[k],b=prev?((const u64*)prev)[k]:0;pc+=__builtin_popcountll(a);pp+=__builtin_popcountll(a&~b);}
  double t0=omp_get_wtime();printf("  level %d: marked %lu, new %lu",n,pc,pp);if(want&&pp<40000){puts(" (too few to sample)");return;}
  int done=0,open=0;FILE*o=want?fopen(("marks_"+mode+"_"+to_string(n)+".txt").c_str(),"a"):nullptr;u64 s0=seed++;
  #pragma omp parallel for schedule(dynamic,1)
  for(int j=0;j<PER;j++){mt19937_64 r(s0*1000003+j);vector<int> B;CB b;for(;;){B.clear();b=idc();while(B.size()<40){int m=Hm[r()%Hm.size()];if(B.size()&&AX[B.back()].ax==AX[m].ax)continue;B.push_back(m);b=mulc(b,AX[m].m);}
      u64 i=lidx(b);if(want?bit(cur,i)&&!(prev&&bit(prev,i)):!bit(cur,i))break;}
    Solver S;int who;vector<int> W;bool ok=S.solve(Y,b,n,who,W);
    #pragma omp critical
    {done+=ok;open+=!ok;if(ok&&o){auto pr=[&](const vector<int>&q){fprintf(o,"%zu",q.size());for(int m:q)fprintf(o," %d",m);fprintf(o,"\n");};pr(X);vector<int> A;if(YA[who]>=0)A.push_back(YA[who]);pr(A);pr(W);pr(B);}}}
  if(o)fclose(o);auto&T=tot[(want?"marked ":"control, not marked ")+mode+" "+to_string(n)];T[0]+=PER;T[1]+=done;T[2]+=open;printf(want?", tested %d, solved %d, OPEN %d, %.1fs\n":", control %d not marked, solvable %d, not solvable %d, %.1fs\n",PER,done,open,omp_get_wtime()-t0);fflush(stdout);}
static void chkcount(const u8*a,u64 got){u64 n=0;
  #pragma omp parallel for reduction(+:n)
  for(u64 k=0;k<NB/8;k++)n+=__builtin_popcountll(((const u64*)a)[k]);if(n!=got){printf("COUNT WRONG %lu %lu\n",n,got);exit(1);}}
int main(int c,char**v){initcube();initc4();inittab();initidx();initmetric(2);string mode=v[1];
  if(mode=="words"){int bad=0;auto P=rd("planwords.txt");ifstream f("plan.txt");u64 k;int a;size_t i=0;for(;f>>k>>a;i++)if(i>=P.size()||P[i].ax!=a||coord(prod(P[i].w))!=k||coord(rep(k))!=k)bad++;printf("planwords: plan lines %zu, word lines %zu, bad %d\n",i,P.size(),bad);
    vector<u64> id;auto Q=rd("singlewords.txt",&id);bad=0;for(size_t j=0;j<Q.size();j++)if(coord(prod(Q[j].w))!=id[j]||coord(rep(id[j]))!=id[j])bad++;set<u64> A(id.begin(),id.end()),B;ifstream g("logs/atm-single.log");string l;int nf=0;while(getline(g,l)){if(l.find("full within")==string::npos){nf++;continue;}B.insert(stoull(l));}
    printf("singlewords: lines %zu, bad %d, log blocks full %zu, log lines not full %d, same set %s\n",Q.size(),bad,B.size(),nf,A==B?"yes":"NO");return 0;}
  int PER=atoi(v[2]),CTRL=atoi(v[3]);seed=atoi(v[4]);for(int m=0;m<45;m++)if(inH(AX[m]))Hm.push_back(m);initclq();
  auto L=rd(mode=="group"?"planwords.txt":"singlewords.txt");
  for(int q=5;q<c;q++){int i=atoi(v[q]);auto&X=L.at(i).w;int ax=L[i].ax;CB x=prod(X);int d0=distk(coord(x));printf("%s line %d, distance %d\n",mode.c_str(),i,d0);fflush(stdout);
    if(mode=="group"){int K=3,W=12;vector<pair<int,int>> o;for(int j=0;j<15;j++)o.push_back({distk(coord(mulc(x,AX[ax*15+j].m))),j});stable_sort(o.begin(),o.end());vector<CB> Y{x};vector<int> YA{-1};for(int j=0;j<K;j++){YA.push_back(ax*15+o[j].second);Y.push_back(mulc(x,AX[YA.back()].m));}
      phase(Y,4,W-1,mB,mU);merge4(mB,mU,mA,true);expandA(mA,mU);phase(Y,W,W,mB,mA);merge4(mB,mA,mU,false);chkcount(mB,expandA(mU,mB));chkcount(mA,expandA(mB,mA));
      probe(mode,mU,nullptr,12,PER,Y,YA,X);if(CTRL)probe(mode,mU,nullptr,12,CTRL,Y,YA,X,false);probe(mode,mB,mU,13,PER,Y,YA,X);probe(mode,mA,mB,14,PER,Y,YA,X);}
    else{int W=max(d0,8);phase({x},4,W,mB,mU);merge4(mB,mU,mA,true);probe(mode,mA,nullptr,W,PER,{x},{-1},X);for(int n=W+1;n<=15;n++){chkcount(mB,expandA(mA,mB));probe(mode,mB,mA,n,PER,{x},{-1},X);swap(mA,mB);}}}
  for(auto&t:tot)printf("TOTAL %s: tested %lu, solved %lu, open %lu\n",t.first.c_str(),t.second[0],t.second[1],t.second[2]);}
