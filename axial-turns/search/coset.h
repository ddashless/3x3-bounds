// All positions of a coset of <U,D,F2,B2,L2,R2> within n turns. METRIC 1 = SQTM (18 turns of cost 1), 2 = ATM (45 turns of cost 1).
#pragma once
#include "kern.h"
#include "cover.h"
struct Entry{u32 w[3];}; // SQTM uses 40 bits, ATM 94: mask0 (child nearer), mask1 (child not farther), distance
static int MET,NG;static vector<int> GX;      // indices into AX of the cost-1 turns
static u32 fsc[495*2048];static u8 fss[495*2048];static u16 tws[16][2187];static u32 ncls;static u32*fsx;/* class*16+symmetry */static u8 minv[16][45];static Entry*ET;
static u64 nxtc[16][46],hc[16];static u8 lastup[46][45]; // last = axis element so far (45 = none)
static __m256i MP[45];static u16 *ftab,*stab,*ttab;
static bool inH(const Gen&g){return g.ax==1||(!(g.a&1)&&!(g.b&1));}
static void initmetric(int M){MET=M;for(int m=0;m<45;m++)if(M==2||costS(AX[m])==1)GX.push_back(m);NG=GX.size();
  for(int i=0;i<NG;i++){u8 b[32];for(int j=0;j<16;j++)b[j]=j<12?AX[GX[i]].m.e[j]:j;for(int j=0;j<16;j++)b[16+j]=j<8?AX[GX[i]].m.c[j]:j;MP[i]=_mm256_loadu_si256((__m256i*)b);}
  auto axi=[&](int ax,int a,int b){for(int m=0;m<45;m++)if(AX[m].ax==ax&&AX[m].a==(a&3)&&AX[m].b==(b&3))return m;return -1;};
  u64 nx[46];nx[45]=(NG==64?0:(1ull<<NG)-1);
  // every cost-2 axis element gets one fixed pair of cost-1 turns
  set<pair<int,int>> pairs;if(M==1)for(int e=0;e<45;e++)if(costS(AX[e])==2){bool f=false;for(int i=0;i<NG&&!f;i++)for(int j=0;j<NG&&!f;j++){auto&p=AX[GX[i]],&q=AX[GX[j]];if(p.ax==AX[e].ax&&q.ax==p.ax&&axi(p.ax,p.a+q.a,p.b+q.b)==e){pairs.insert({GX[i],j});f=true;}}if(!f)abort();}
  for(int l=0;l<45;l++){nx[l]=0;for(int j=0;j<NG;j++){auto&g=AX[GX[j]];if(g.ax!=AX[l].ax){nx[l]|=1ull<<j;lastup[l][j]=GX[j];}else if(pairs.count({l,j})){nx[l]|=1ull<<j;lastup[l][j]=axi(g.ax,g.a+AX[l].a,g.b+AX[l].b);}}}
  for(int j=0;j<NG;j++)lastup[45][j]=GX[j];
  for(int i=0;i<16;i++){u8 mm[45];for(int j=0;j<NG;j++){CB c=conj(AX[GX[j]].m,i);int k=-1;for(int q=0;q<NG;q++){auto&g=AX[GX[q]].m;if(g.c==c.c&&g.co==c.co&&g.e==c.e&&g.eo==c.eo)k=q;}if(k<0)abort();mm[j]=k;minv[i][k]=j;}
    for(int l=0;l<46;l++){nxtc[i][l]=0;for(int j=0;j<NG;j++)if(nx[l]>>j&1)nxtc[i][l]|=1ull<<mm[j];}hc[i]=0;for(int j=0;j<NG;j++)if(inH(AX[GX[j]]))hc[i]|=1ull<<mm[j];}
  for(int t=0;t<2187;t++){CB x=fromtw(t);for(int i=0;i<16;i++)tws[i][t]=tw(conj(x,i));}
  vector<u32> img(495*2048*16);
  #pragma omp parallel for
  for(int k=0;k<495*2048;k++){CB x=rep((u64)k*2187);for(int i=0;i<16;i++){CB y=conj(x,i);img[k*16+i]=sl(y)*2048+fl(y);}}
  vector<u32> reps;vector<u32> id(495*2048,~0u);for(int k=0;k<495*2048;k++){u32 m=~0u;int b=0;for(int i=0;i<16;i++)if(img[k*16+i]<m){m=img[k*16+i];b=i;}if(m==(u32)k){id[k]=reps.size();reps.push_back(k);}fsc[k]=id[m];fss[k]=b;}ncls=reps.size();fsx=big<u32>(495*2048);for(int k=0;k<495*2048;k++)fsx[k]=fsc[k]*16+fss[k];
  ET=big<Entry>((u64)ncls*2187);string fn="entry"+to_string(M)+".bin";FILE*f=fopen(fn.c_str(),"rb");if(f){if(fread(ET,12,(u64)ncls*2187,f)!=(u64)ncls*2187)abort();fclose(f);return;}
  u8*d=big<u8>(NCO);memset(d,99,NCO);d[co(0,0,c4i[0xF00])]=0;
  for(int l=0;;l++){u64 n=0;
    #pragma omp parallel for reduction(+:n) schedule(dynamic,64)
    for(int sf=0;sf<495*2048;sf++){int s=sf>>11,ff=sf&2047;for(int t=0;t<2187;t++)if(d[(u64)sf*2187+t]==l){n++;for(int m:GX){u8&z=d[co(TT[m][t],FT[m][ff],ST[m][s])];if(z>l+1)z=l+1;}}}
    if(!n)break;}
  #pragma omp parallel for schedule(dynamic,16)
  for(u32 c=0;c<ncls;c++){int s=reps[c]>>11,ff=reps[c]&2047;for(int t=0;t<2187;t++){int dd=d[(u64)reps[c]*2187+t];u64 a=0,b=0;for(int j=0;j<NG;j++){int m=GX[j];int e=d[co(TT[m][t],FT[m][ff],ST[m][s])];if(e<dd)a|=1ull<<j;if(e<=dd)b|=1ull<<j;}
      unsigned __int128 v=(unsigned __int128)a|(unsigned __int128)b<<45|(unsigned __int128)dd<<90;Entry&E=ET[(u64)c*2187+t];E.w[0]=v;E.w[1]=v>>32;E.w[2]=v>>64;}}
  munmap(d,NCO);f=fopen(fn.c_str(),"wb");fwrite(ET,12,(u64)ncls*2187,f);fclose(f);
}
alignas(64) static u16 RKA[4096];static u8 RKB[4096];static u8 rk4[256];static u32 GIX[NC];
static inline int rk8(u64 q){u32 k=_pext_u64(q,0x0707070707070707ull);return RKA[k&4095]*24+RKB[k>>12];}
static void initidx(){initperm();for(int i=0;i<NC;i++){u64 q;memcpy(&q,&PC[i],8);u32 k=_pext_u64(q,0x0707070707070707ull);RKA[k&4095]=i/24;RKB[k>>12]=i%24;GI g=gi[i];GIX[i]=((g.j%15)*168+g.s)*8+g.e;}
  int n=0;array<u8,4> p{0,1,2,3};do{rk4[p[0]|p[1]<<2|p[2]<<4|p[3]<<6]=n++;}while(next_permutation(p.begin(),p.end()));}
struct Node{__m256i p;u32 fs;u16 t;u8 last;};
static inline u64 leafidx(__m256i p){__m128i e=_mm256_castsi256_si128(p);u64 lo=_mm_cvtsi128_si64(e);u32 hi=_mm_extract_epi32(e,2);u64 c=_mm_extract_epi64(_mm256_extracti128_si256(p,1),0);
  int s=rk4[_pext_u32(hi,0x03030303)];return((u64)(s*NC+rk8(c))*ROW)*8+GIX[rk8(lo)];}
// Completions: for every coset state y within KC turns of H, all words of exactly KC turns from y whose last turn enters H from outside H-turns.
static bool RED=false;/* ATM: keep one of every 4 last turns that differ by half turns of the same axis; words ending on the x axis go to a second bitmap */static int KC;struct Comp{u64 key;u32 off;u32 n;};static vector<Comp> CT;static u64 CTmask;static vector<array<u8,32>> CPm;static vector<u8> CF,CX;static u64 nxl[46]; // nxl: plain-frame allowed turns
static inline u64 hsh(u64 k){return (k*0x9E3779B97F4A7C15ull>>40)&CTmask;}
static void initcomp(int k){KC=k;for(int l=0;l<46;l++){nxl[l]=0;for(int j=0;j<NG;j++)for(int b=0;b<NG;b++)if((nxtc[0][l]>>b&1)&&minv[0][b]==j)nxl[l]|=1ull<<j;}
  u64 hp=0;for(int j=0;j<NG;j++)if(inH(AX[GX[j]]))hp|=1ull<<j;
  struct S{int s,f,t;};map<u64,vector<pair<u8,array<u8,32>>>> M; // walk every canonical word; words are built from the H end backwards
  // y --w--> H. Start at H, prepend turns: y' = y * m^-1.
  vector<int> invg(NG);for(int i=0;i<NG;i++)for(int j=0;j<NG;j++){auto&p=AX[GX[i]],&q=AX[GX[j]];if(p.ax==q.ax&&(p.a+q.a)%4==0&&(p.b+q.b)%4==0)invg[i]=j;}
  vector<int> w;function<void(S)> go=[&](S y){if((int)w.size()==k){ // w holds the last turn first; check the forward word is canonical
      int last=45;for(int i=k-1;i>=0;i--){if(!(nxl[last]>>w[i]&1))return;last=lastup[last][w[i]];}
      CB p=idc();for(int i=k-1;i>=0;i--)p=mulc(p,AX[GX[w[i]]].m);array<u8,32> b;for(int j=0;j<16;j++)b[j]=j<12?p.e[j]:j;for(int j=0;j<16;j++)b[16+j]=j<8?p.c[j]:j;if(RED)b[31]=AX[GX[w[0]]].ax==0?1:0;M[co(y.t,y.f,y.s)].push_back({(u8)w[k-1],b});return;}
    for(int j=0;j<NG;j++){if(w.empty()){if(hp>>j&1)continue;if(RED&&(AX[GX[j]].a>1||AX[GX[j]].b>1))continue;}else{int ax=AX[GX[w.back()]].ax;if(MET==2&&AX[GX[j]].ax==ax)continue;if(w.size()>1&&AX[GX[j]].ax==ax&&AX[GX[w[w.size()-2]]].ax==ax)continue;}
      int g=GX[invg[j]];w.push_back(j);go({ST[g][y.s],FT[g][y.f],TT[g][y.t]});w.pop_back();}};
  go({c4i[0xF00],0,0});
  u64 cap=1;while(cap<M.size()*3)cap*=2;CTmask=cap-1;CT.assign(cap,Comp{~0ull,0,0});
  for(auto&kv:M){stable_sort(kv.second.begin(),kv.second.end(),[](auto&a,auto&b){return a.first<b.first;});u64 h=hsh(kv.first);while(CT[h].key!=~0ull)h=(h+1)&CTmask;CT[h]={kv.first,(u32)CPm.size(),(u32)kv.second.size()};for(auto&x:kv.second){if(RED){CX.push_back(x.second[31]);x.second[31]=15;}CPm.push_back(x.second);CF.push_back(x.first);}}
  fprintf(stderr,"completions: %zu states %zu words\n",M.size(),CPm.size());}
// Leaves are sorted into 1 MB regions of the bitmap first, so the bitmap is updated inside the cache.
static const int BSH=23,NBK=(int)((24ull*NC*ROW*8)>>BSH)+1,BCAP=1<<13;static u8*BX;static u32*bkmem[64];static atomic_flag bklock[8192];
struct Enum{u8*B;u64 leaves=0,nodes=0;static const int W=256;vector<vector<Node>> buf;u32*mem;vector<u32> cnt;u32*st;
  Enum(u8*b):B(b),buf(24),cnt(2*NBK,0){int t=omp_get_thread_num();if(!bkmem[t])bkmem[t]=big<u32>((u64)2*NBK*BCAP);mem=bkmem[t];st=(u32*)aligned_alloc(64,2*NBK*64);}
  ~Enum(){free(st);}
  void applyb(int k,const u32*p,int n){while(bklock[k].test_and_set(memory_order_acquire))_mm_pause();u8*r=(k<NBK?B:BX-((u64)NBK<<(BSH-3)))+((u64)k<<(BSH-3));for(int i=0;i<n;i++)r[p[i]>>3]|=1<<(p[i]&7);bklock[k].clear(memory_order_release);}
  void flush(){_mm_sfence();for(int k=0;k<2*NBK;k++){int f=cnt[k]&~15;if(f)applyb(k,mem+(u64)k*BCAP,f);if(cnt[k]&15)applyb(k,st+k*16,cnt[k]&15);leaves+=cnt[k];cnt[k]=0;}}
  inline void leaf(__m256i p,int xa=0){u64 x=leafidx(p);u32 k=(x>>BSH)+(xa?NBK:0),v=x&((1u<<BSH)-1);u32 c=cnt[k];st[k*16+(c&15)]=v;c++;if(!(c&15)){_mm512_stream_si512((__m512i*)(mem+(u64)k*BCAP+c-16),_mm512_load_si512(st+k*16));if(c==(u32)BCAP){_mm_sfence();applyb(k,mem+(u64)k*BCAP,c);leaves+=c;c=0;}}cnt[k]=c;}
  void fin(const Node*nd,int n){nodes+=n;u64 h[W];for(int i=0;i<n;i++){h[i]=hsh((u64)nd[i].fs*2187+nd[i].t);_mm_prefetch((char*)&CT[h[i]],_MM_HINT_T0);}
    const Comp*q[W];for(int i=0;i<n;i++){u64 k=(u64)nd[i].fs*2187+nd[i].t,x=h[i];while(CT[x].key!=k&&CT[x].key!=~0ull)x=(x+1)&CTmask;q[i]=CT[x].key==k?&CT[x]:nullptr;if(q[i]){const char*p=(const char*)&CPm[q[i]->off];int b=min<int>(q[i]->n*32,512);for(int o=0;o<b;o+=64)_mm_prefetch(p+o,_MM_HINT_T0);_mm_prefetch((const char*)&CF[q[i]->off],_MM_HINT_T0);}}
    for(int i=0;i<n;i++)if(q[i]){u64 al=nxl[nd[i].last];const u32 o=q[i]->off,e=o+q[i]->n;__m256i p=nd[i].p;for(u32 x=o;x<e;x++)if(al>>CF[x]&1)leaf(_mm256_shuffle_epi8(_mm256_loadu_si256((const __m256i*)&CPm[x]),p),RED?CX[x]:0);}}
  void run(const Node*nd,int n,int r){if(r==KC){fin(nd,n);return;}nodes+=n;u64 ei[W];int si[W];for(int i=0;i<n;i++){u32 xx=fsx[nd[i].fs];int s=xx&15;si[i]=s;ei[i]=(u64)(xx>>4)*2187+tws[s][nd[i].t];_mm_prefetch((char*)&ET[ei[i]],_MM_HINT_T0);}
    auto&o=buf[r];if(o.size()<W+64)o.resize(W+64);int k=0;
    for(int i=0;i<n;i++){Entry&E=ET[ei[i]];unsigned __int128 v=E.w[0]|(unsigned __int128)E.w[1]<<32|(unsigned __int128)E.w[2]<<64;int d=(int)(v>>90);if(d>r)continue;const u64 M45=(1ull<<45)-1;u64 m=r==d?(u64)v&M45:r==d+1?(u64)(v>>45)&M45:M45;int s=si[i];m&=nxtc[s][nd[i].last];
      if(r==1){m&=~hc[s];while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;leaf(_mm256_shuffle_epi8(MP[j],nd[i].p));}continue;}
      while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;int g=GX[j];Node&q=o[k++];q.p=_mm256_shuffle_epi8(MP[j],nd[i].p);int f=nd[i].fs;q.fs=ST[g][f>>11]*2048+FT[g][f&2047];q.t=TT[g][nd[i].t];q.last=lastup[nd[i].last][j];if(r-1==KC)_mm_prefetch((char*)&CT[hsh((u64)q.fs*2187+q.t)],_MM_HINT_T0);else _mm_prefetch((char*)&fsx[q.fs],_MM_HINT_T0);if(k==W){run(o.data(),W,r-1);k=0;}}
    }
    if(k)run(o.data(),k,r-1);}
};
static Node root(const CB&x){Node n;u8 b[32];for(int j=0;j<16;j++)b[j]=j<12?x.e[j]:j;for(int j=0;j<16;j++)b[16+j]=j<8?x.c[j]:j;n.p=_mm256_loadu_si256((__m256i*)b);n.fs=sl(x)*2048+fl(x);n.t=tw(x);n.last=45;return n;}
// all words of exactly n turns that enter H with their last turn
static u64 words(const CB&x,int n,u8*B){vector<Node> L{root(x)};int r=n;if(coord(x)==coord(idc())&&n==0){Enum e(B);e.leaf(L[0].p);e.flush();return 1;}if(n==0)return 0;
  while(r>max(2,KC)&&L.size()<20000){vector<Node> o;for(auto&q:L){int s=fss[q.fs];Entry&E=ET[(u64)fsc[q.fs]*2187+tws[s][q.t]];unsigned __int128 v=E.w[0]|(unsigned __int128)E.w[1]<<32|(unsigned __int128)E.w[2]<<64;int d=(int)(v>>90);if(d>r)continue;u64 M45=(1ull<<45)-1,m=r==d?(u64)v&M45:r==d+1?(u64)(v>>45)&M45:M45;m&=nxtc[s][q.last];
      while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;int g=GX[j];Node y;y.p=_mm256_shuffle_epi8(MP[j],q.p);y.fs=ST[g][q.fs>>11]*2048+FT[g][q.fs&2047];y.t=TT[g][q.t];y.last=lastup[q.last][j];o.push_back(y);}}L.swap(o);r--;if(L.empty())return 0;}
  u64 tot=0;
  #pragma omp parallel reduction(+:tot)
  {Enum e(B);
   #pragma omp for schedule(dynamic,1)
   for(size_t i=0;i<L.size();i+=16)e.run(&L[i],min<size_t>(16,L.size()-i),r);
   e.flush();tot+=e.leaves;}
  return tot;}
// right translates by turns inside H
static u8 par4[24];static vector<Tr> HT;static vector<int> HC; // HC: which previous level (cost)
static void inith(){array<u8,4> p{0,1,2,3};int n=0;vector<array<u8,4>> P;do{int o=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)o^=p[j]<p[i];par4[n++]=o;P.push_back(p);}while(next_permutation(p.begin(),p.end()));
  for(int m=0;m<45;m++){auto&g=AX[m];if(!inH(g))continue;int c=MET==2?1:costS(g);if(MET==1&&g.ax==1&&c==2)continue;Tr t;P8 cc,ee;for(int i=0;i<8;i++){cc[i]=g.m.c[i];ee[i]=g.m.e[i];}mkgear(t,ee);P8 ic=inv8(cc);for(int r=0;r<NC;r++)t.ci[r]=rk(mul(PC[r],ic));
    for(int z=0;z<24;z++){u8 q=0;for(int i=0;i<4;i++)q|=(g.m.e[8+P[z][i]]-8)<<(2*i);t.zi[rk4[q]]=z;}HT.push_back(t);HC.push_back(c);}}
static u64 expand(const u8*a1,const u8*a2,u8*b){u64 n=0;int K=HT.size(); // b = a1 + a1*(cost 1 turns) + a2*(cost 2 turns)
  #pragma omp parallel for schedule(dynamic,256) reduction(+:n)
  for(int r=0;r<NR;r++){int z=r/NC,cc=r%NC;Acc A;load(A,a1+(u64)r*ROW);const u8*s[24];for(int i=0;i<K;i++){s[i]=(HC[i]==1?a1:a2)+(u64)(HT[i].zi[z]*NC+HT[i].ci[cc])*ROW;prow(s[i]);}
    int pe=par[cc]^par4[z];for(int i=0;i<K;i++)apply(A,HT[i],pe,s[i]);store(A,b+(u64)r*ROW);n+=cnt(A);}
  return n;}
// ATM expansion b = a * ({1} + all turns in H), done per <U,D> orbit of the corner permutation so that rows are read once.
static vector<array<u16,16>> ORB;static Tr UDt[2][3];static vector<Tr> SIDE;static u8 orbmv[2][3][16];
static void initorb(){auto mk=[&](const Gen&g){Tr t;P8 cc,ee;for(int i=0;i<8;i++){cc[i]=g.m.c[i];ee[i]=g.m.e[i];}mkgear(t,ee);P8 ic=inv8(cc);for(int r=0;r<NC;r++)t.ci[r]=rk(mul(PC[r],ic));array<u8,4> p{0,1,2,3};do{u8 q=0,s=0;for(int i=0;i<4;i++){q|=(g.m.e[8+p[i]]-8)<<(2*i);s|=p[i]<<(2*i);}t.zi[rk4[q]]=rk4[s];}while(next_permutation(p.begin(),p.end()));return t;};
  for(auto&g:AX)if(inH(g)){if(g.ax==1){if(g.a&&!g.b)UDt[0][g.a-1]=mk(g);if(g.b&&!g.a)UDt[1][g.b-1]=mk(g);}else SIDE.push_back(mk(g));}
  vector<char> seen(NC,0);for(int c=0;c<NC;c++)if(!seen[c]){array<u16,16> o;for(int i=0;i<4;i++)for(int j=0;j<4;j++){int x=c;if(i)x=UDt[0][i-1].ci[x];if(j)x=UDt[1][j-1].ci[x];o[i*4+j]=x;seen[x]=1;}ORB.push_back(o);
    for(int f=0;f<2;f++)for(int k=0;k<3;k++)for(int i=0;i<16;i++){int x=UDt[f][k].ci[o[i]];int q=-1;for(int j=0;j<16;j++)if(o[j]==x)q=j;if(q<0)abort();if(ORB.size()==1)orbmv[f][k][i]=q;else if(orbmv[f][k][i]!=q)abort();}}
  if(ORB.size()!=2520)abort();}
static u64 expandA(const u8*a,u8*b,u8*orto=nullptr){u64 n=0; // also ORs the result into orto
  #pragma omp parallel for schedule(dynamic,32) reduction(+:n)
  for(int zo=0;zo<24*2520;zo++){int z=zo/2520;auto&o=ORB[zo%2520];alignas(64) static thread_local u8 R0[16][ROW+64],R1[16][ROW+64];Acc A[16];
    for(int i=0;i<16;i++){const u8*s=a+(u64)(z*NC+o[i])*ROW;prow(s);}
    for(int i=0;i<16;i++)memcpy(R0[i],a+(u64)(z*NC+o[i])*ROW,ROW);
    int pe[16];for(int i=0;i<16;i++)pe[i]=par[o[i]]^par4[z];
    for(int i=0;i<16;i++){load(A[i],R0[i]);for(int k=0;k<3;k++)apply(A[i],UDt[0][k],pe[i],R0[orbmv[0][k][i]]);store(A[i],R1[i]);}
    for(int i=0;i<16;i++){const u8*s[6];for(int k=0;k<6;k++){s[k]=a+(u64)(SIDE[k].zi[z]*NC+SIDE[k].ci[o[i]])*ROW;prow(s[k]);}
      for(int k=0;k<3;k++)apply(A[i],UDt[1][k],pe[i],R1[orbmv[1][k][i]]);for(int k=0;k<6;k++)apply(A[i],SIDE[k],pe[i],s[k]);
      if(b)store(A[i],b+(u64)(z*NC+o[i])*ROW);if(orto){u8*q=orto+(u64)(z*NC+o[i])*ROW;Acc O;load(O,q);for(int w=0;w<45;w++)O.v[w]=_mm512_or_si512(O.v[w],A[i].v[w]);store(O,q);n+=cnt(O);}else n+=cnt(A[i]);}}
  return n;}
// RED: d |= Z closed under half turns of the z axis | X closed under half turns of the x axis
static void merge4(const u8*Z,const u8*X,u8*d,bool fresh){
  #pragma omp parallel for schedule(dynamic,256)
  for(int r=0;r<NR;r++){int z=r/NC,cc=r%NC;Acc A;u8*q=d+(u64)r*ROW;const u8*s[6];for(int k=0;k<6;k++){s[k]=(k<3?X:Z)+(u64)(SIDE[k].zi[z]*NC+SIDE[k].ci[cc])*ROW;prow(s[k]);}
    if(fresh)zero(A);else load(A,q);for(const u8*p:{Z+(u64)r*ROW,X+(u64)r*ROW})for(int b=0;b<15;b++)for(int k=0;k<3;k++)A.v[b*3+k]=_mm512_or_si512(A.v[b*3+k],_mm512_maskz_loadu_epi8(MK[k],p+168*b+64*k));
    int pe=par[cc]^par4[z];for(int k=0;k<6;k++)apply(A,SIDE[k],pe,s[k]);store(A,q);}}
