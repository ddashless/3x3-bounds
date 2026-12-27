// Independent coset checker for the 3x3x3 in the axial turn metric. AVX-512.
// A position is a pair of cubie tables; applying a move after x gives new[i]=x[m[i]].
#include <immintrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <atomic>
#include <string>
#include <chrono>
#include <sys/mman.h>
#include <omp.h>
#include "geo.h"
using namespace std;
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
#define CHECK(x) do{if(!(x)){fprintf(stderr,"CHECK failed %s:%d %s\n",__FILE__,__LINE__,#x);exit(3);}}while(0)

struct Cube{u8 cp[8],co[8],ep[12],eo[12];};
static Cube ident(){Cube c;memset(&c,0,sizeof c);for(int i=0;i<8;i++)c.cp[i]=i;for(int i=0;i<12;i++)c.ep[i]=i;return c;}
static Cube mul(const Cube&x,const Cube&m){Cube r;
  for(int i=0;i<8;i++){r.cp[i]=x.cp[m.cp[i]];r.co[i]=(x.co[m.cp[i]]+m.co[i])%3;}
  for(int i=0;i<12;i++){r.ep[i]=x.ep[m.ep[i]];r.eo[i]=x.eo[m.ep[i]]^m.eo[i];}return r;}
// axis 0 U/D, 1 F/B, 2 L/R. move id = axis*16 + a*4 + b (a: U,F,L quarter turns; b: D,B,R). a=b=0 is no move.
static Cube M[48];
static void initMoves(){Cube q[6];for(int f=0;f<6;f++){memcpy(q[f].cp,CP[f],8);memcpy(q[f].co,CO[f],8);memcpy(q[f].ep,EP[f],12);memcpy(q[f].eo,EO[f],12);}
  for(int x=0;x<3;x++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){Cube c=ident();for(int i=0;i<a;i++)c=mul(c,q[2*x]);for(int i=0;i<b;i++)c=mul(c,q[2*x+1]);M[x*16+a*4+b]=c;}}
static bool inHmove(int m){return m<16||(!(m&1)&&!((m>>2)&1));}

// ---- coordinates that are constant on H·x
static u16 coM[48][2187],eoM[48][2048],slM[48][495];static int slIdx[4096],slMask[495];
static int coOf(const Cube&c){int r=0;for(int i=0;i<7;i++)r=r*3+c.co[i];return r;}
static int eoOf(const Cube&c){int r=0;for(int i=0;i<11;i++)r=r*2+c.eo[i];return r;}
static int slOf(const Cube&c){int m=0;for(int i=0;i<12;i++)if(c.ep[i]>=8)m|=1<<i;return slIdx[m];}
static void initCoords(){memset(slIdx,-1,sizeof slIdx);int n=0;for(int m=0;m<4096;m++)if(__builtin_popcount(m)==4){slIdx[m]=n;slMask[n++]=m;}CHECK(n==495);
  for(int k=0;k<48;k++){
    for(int c=0;c<2187;c++){Cube x=ident();int v=c,s=0;for(int i=6;i>=0;i--){x.co[i]=v%3;s+=v%3;v/=3;}x.co[7]=(3-s%3)%3;coM[k][c]=coOf(mul(x,M[k]));}
    for(int c=0;c<2048;c++){Cube x=ident();int v=c,s=0;for(int i=10;i>=0;i--){x.eo[i]=v&1;s^=v&1;v>>=1;}x.eo[11]=s;eoM[k][c]=eoOf(mul(x,M[k]));}
    for(int c=0;c<495;c++){Cube x=ident();int a=8,b=0;for(int i=0;i<12;i++)x.ep[i]=(slMask[c]>>i&1)?a++:b++;slM[k][c]=slOf(mul(x,M[k]));}}}
static const u64 NC=2187ull*495*2048;
static inline u64 cidx(u32 co,u32 sl,u32 eo){return ((u64)co*495+sl)*2048+eo;}
static u8*dist;
static u8* big(u64 n){void*p=mmap(0,n,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);CHECK(p!=MAP_FAILED);madvise(p,n,MADV_HUGEPAGE);return(u8*)p;}
static void initDist(const char*fn){dist=big(NC);FILE*f=fopen(fn,"rb");if(f){CHECK(fread(dist,1,NC,f)==NC);fclose(f);return;}
  #pragma omp parallel for
  for(u64 i=0;i<NC;i+=4096)memset(dist+i,255,min<u64>(4096,NC-i));
  Cube e=ident();dist[cidx(coOf(e),slOf(e),eoOf(e))]=0;u64 tot=1;
  for(int d=0;tot<NC;d++){bool back=tot>NC/10;u64 nw=0;
    #pragma omp parallel for collapse(2) schedule(dynamic,64) reduction(+:nw)
    for(int c=0;c<2187;c++)for(int s=0;s<495;s++){u8*row=dist+cidx(c,s,0);
      if(!back){for(int o=0;o<2048;o++)if(row[o]==d)for(int k=0;k<48;k++)if(k&15){u8*p=dist+cidx(coM[k][c],slM[k][s],eoM[k][o]);u8 x=255;if(*p==255&&__atomic_compare_exchange_n(p,&x,(u8)(d+1),false,__ATOMIC_RELAXED,__ATOMIC_RELAXED))nw++;}}
      else{for(int k=0;k<48;k++)if(k&15){const u8*r2=dist+cidx(coM[k][c],slM[k][s],0);for(int o=0;o<2048;o++)if(row[o]==255&&r2[eoM[k][o]]==d){row[o]=d+1;nw++;}}}}
    tot+=nw;fprintf(stderr,"dist %d: %llu\n",d+1,(unsigned long long)nw);CHECK(nw);}
  f=fopen(fn,"wb");CHECK(f&&fwrite(dist,1,NC,f)==NC);fclose(f);}

// ---- indexing H: corners 40320, eight U/D edges 40320 = 1680 blocks * 24, middle edges 24 split by parity
static u16 T1[4096];static u8 T2[4096],T3[256];
static u8 P8[40320][8];static u8 S4[24][4];
static inline u32 rank8(u64 x){u32 b=_pext_u64(x,0x0707070707070707ull);return T1[b&4095]*24+T2[b>>12];}
static bool odd(const u8*p,int n){int s=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)s^=p[j]>p[i];return s;}
static void orderHalves(){ // hill climb with a fixed seed; any order is valid, this one only makes shv short
  u8 o[12];for(int i=0;i<12;i++)o[i]=i;int mp[4][12];auto pk=[](const u8*s){return s[0]|s[1]<<2|s[2]<<4|s[3]<<6;};int gi=0;
  for(int k:{24,18,40,34}){for(int i=0;i<12;i++){u8 t[4];for(int j=0;j<4;j++)t[j]=S4[2*i][M[k].ep[8+j]-8];mp[gi][i]=T3[pk(t)]>>1;}gi++;}
  auto cost=[&](){int c=0;u8 q[12];for(int i=0;i<12;i++)q[o[i]]=i;for(int g=0;g<4;g++){u32 seen=0;for(int i=0;i<12;i++)seen|=1u<<(o[mp[g][i]]-o[i]+12);c+=__builtin_popcount(seen);}(void)q;return c;};
  int best=cost();u8 bo[12];memcpy(bo,o,12);u32 z=12345;for(int rep=0;rep<300;rep++){for(int i=11;i>0;i--){z=z*1664525+1013904223;swap(o[i],o[(z>>8)%(i+1)]);}int c=cost();bool im=true;while(im){im=false;for(int i=0;i<12;i++)for(int j=0;j<i;j++){swap(o[i],o[j]);int d=cost();if(d<c)c=d,im=true;else swap(o[i],o[j]);}}if(c<best)best=c,memcpy(bo,o,12);}
  u8 n[24][4];for(int i=0;i<12;i++)memcpy(n[2*bo[i]],S4[2*i],8);memcpy(S4,n,96);}
static void initRanks(){int n=0;for(int v=0;v<4096;v++){int d[4]={v&7,v>>3&7,v>>6&7,v>>9&7};bool ok=true;for(int i=0;i<4;i++)for(int j=0;j<i;j++)if(d[i]==d[j])ok=false;if(!ok)continue;
    T1[v]=n++;int r=0;for(int i=0;i<4;i++){int c=0;for(int j=i+1;j<4;j++)c+=d[j]<d[i];r=r*(4-i)+c;}T2[v]=r;}CHECK(n==1680);
  u8 p[8]={0,1,2,3,4,5,6,7};int cnt=0;do{u64 x;memcpy(&x,p,8);memcpy(P8[rank8(x)],p,8);cnt++;}while(next_permutation(p,p+8));CHECK(cnt==40320);
  for(int i=0;i<40320;i++){u64 x;memcpy(&x,P8[i],8);CHECK((int)rank8(x)==i);}
  // pair each arrangement with the one that exchanges labels 2 and 3, so that moves (which act on places) keep pairs together
  u8 s[4]={0,1,2,3};n=0;auto pk=[](const u8*s){return s[0]|s[1]<<2|s[2]<<4|s[3]<<6;};memset(T3,255,256);do if(T3[pk(s)]==255){T3[pk(s)]=n;memcpy(S4[n++],s,4);u8 t[4];for(int i=0;i<4;i++)t[i]=s[i]<2?s[i]:5-s[i];T3[pk(t)]=n;memcpy(S4[n++],t,4);}while(next_permutation(s,s+4));CHECK(n==24);
  orderHalves();for(int i=0;i<24;i++)T3[pk(S4[i])]=i;
  for(int i=0;i<24;i+=2)CHECK(odd(S4[i],4)!=odd(S4[i+1],4));}
static vector<char>podd;
static const u64 NW=40320ull*40320;
// ---- sweeps: right multiplication by H moves
// The four generators per sweep are x -> union over a group of turns of one axis.
static u16 cpDst[48][40320];               // corner page after the move
static u16 epSrc[48][40320];               // new ep index -> old ep index (used for U and D)
static u16 blDst[48][1680];static u8 inSrc[48][24]; // F2 B2 L2 R2: block moves, inner order moves
struct Sh{int n;int s[12];u16 m[12];};static Sh sh[48];
static bool side[48];static void initSweeps(){podd.resize(40320);for(int i=0;i<40320;i++)podd[i]=odd(P8[i],8);
  for(int k=0;k<48;k++)if((k&15)&&inHmove(k)){const Cube&m=M[k];
    for(int i=0;i<8;i++)CHECK(m.ep[i]<8);
    for(int i=0;i<40320;i++){u8 a[8],b[8];for(int j=0;j<8;j++)a[j]=P8[i][m.cp[j]],b[j]=P8[i][m.ep[j]];u64 x;memcpy(&x,a,8);cpDst[k][i]=rank8(x);memcpy(&x,b,8);epSrc[k][rank8(x)]=i;}
    side[k]=true;{for(int d=0;d<40320;d++){int s=epSrc[k][d];blDst[k][s/24]=d/24;inSrc[k][d%24]=s%24;}
      for(int d=0;d<40320;d++){int s=epSrc[k][d];if(!(blDst[k][s/24]==d/24&&inSrc[k][d%24]==s%24))side[k]=false;}}
    // effect on the 12 half-indices of the middle edges; must be the same for both parities
    int mp[12];for(int i=0;i<24;i++){u8 t[4];for(int j=0;j<4;j++)t[j]=S4[i][m.ep[8+j]-8];int r=T3[t[0]|t[1]<<2|t[2]<<4|t[3]<<6];if(i&1)CHECK(mp[i>>1]==r>>1);else mp[i>>1]=r>>1;}
    Sh&q=sh[k];q.n=0;for(int i=0;i<12;i++){int s=mp[i]-i,j;for(j=0;j<q.n&&q.s[j]!=s;j++);if(j==q.n){q.s[j]=s;q.m[j]=0;q.n++;}q.m[j]|=1<<i;}}}
static void orSide(u16*,const u16*,int);static void orUD(u16*,const u16*,int);
static inline void orMove(u16*d,const u16*s,int k){if(side[k])orSide(d,s,k);else orUD(d,s,k);}
// d |= (s moved by k)
template<int N> static void orSideN(u16*d,const u16*s,int k){u16 ix[32];for(int i=0;i<32;i++)ix[i]=i<24?inSrc[k][i]:31;const __m512i p=_mm512_loadu_si512(ix);const Sh&q=sh[k];const __mmask32 K=0xffffff;
  __m512i m[N];__m512i l[N];bool left[N];for(int j=0;j<N;j++){m[j]=_mm512_set1_epi16(q.m[j]);left[j]=q.s[j]>=0;l[j]=_mm512_set1_epi16(abs(q.s[j]));}
  const u16*bd=blDst[k];
  for(int b=0;b<1680;b++){__m512i v=_mm512_permutexvar_epi16(p,_mm512_maskz_loadu_epi16(K,s+b*24));u16*t=d+bd[b]*24;__m512i r=_mm512_maskz_loadu_epi16(K,t);
    for(int j=0;j<N;j++){__m512i x=_mm512_and_si512(v,m[j]);r=_mm512_or_si512(r,left[j]?_mm512_sllv_epi16(x,l[j]):_mm512_srlv_epi16(x,l[j]));}
    _mm256_storeu_si256((__m256i*)t,_mm512_castsi512_si256(r));_mm_storeu_si128((__m128i*)(t+16),_mm512_extracti32x4_epi32(r,2));}}
static void orSide(u16*d,const u16*s,int k){switch(sh[k].n){case 1:return orSideN<1>(d,s,k);case 2:return orSideN<2>(d,s,k);case 3:return orSideN<3>(d,s,k);case 4:return orSideN<4>(d,s,k);case 5:return orSideN<5>(d,s,k);default:CHECK(0);}}
static void orUD(u16*d,const u16*s,int k){const u16*e=epSrc[k];for(int i=0;i<40320;i+=16){__m512i ix=_mm512_cvtepu16_epi32(_mm256_loadu_si256((const __m256i*)(e+i)));
    __m256i v=_mm512_cvtepi32_epi16(_mm512_i32gather_epi32(ix,s,2));_mm256_storeu_si256((__m256i*)(d+i),_mm256_or_si256(v,_mm256_loadu_si256((const __m256i*)(d+i))));}}
typedef vector<int> Orb;static vector<Orb> orb[3];
static const int GEN[3][4]={{4,8,1,2},{24,18,-1,-1},{40,34,-1,-1}}; // U U2 D D2 | F2 B2 | L2 R2
static void initOrb(){for(int x=0;x<3;x++){vector<char>see(40320,0);for(int i=0;i<40320;i++)if(!see[i]){Orb o;o.push_back(i);see[i]=1;for(size_t j=0;j<o.size();j++)for(int g:GEN[x])if(g>=0){int t=cpDst[g][o[j]];if(!see[t]){see[t]=1;o.push_back(t);}}orb[x].push_back(o);}}}
static const size_t PG=40320+64; // spare room for the 32-bit gathers
// T = S together with every S·a for H-moves a. Returns the number of set bits in T.
static u64 sweep(const u16*S,u16*T){u64 cnt=0;
  #pragma omp parallel reduction(+:cnt)
  {u16*buf=(u16*)aligned_alloc(64,16*PG*2),*A=(u16*)aligned_alloc(64,4*PG*2);vector<int>pos(40320);
   for(int x=0;x<3;x++){
    #pragma omp for schedule(dynamic,8)
    for(size_t oi=0;oi<orb[x].size();oi++){const Orb&o=orb[x][oi];int n=o.size();for(int i=0;i<n;i++){pos[o[i]]=i;memcpy(buf+i*PG,S+(u64)o[i]*40320,80640);}
      for(int h=0;h<4;h+=2)if(GEN[x][h]>=0){int g1=GEN[x][h],g2=GEN[x][h+1];u32 done=0; // times (1+g1)(1+g2), on small sets of pages
        for(int i=0;i<n;i++)if(!(done>>i&1)){int w[4],m=0;w[m++]=i;done|=1u<<i;
          for(int j=0;j<m;j++)for(int g:{g1,g2}){int t=pos[cpDst[g][o[w[j]]]];if(!(done>>t&1)){done|=1u<<t;w[m++]=t;}}
          int p1[4],p2[4];for(int j=0;j<m;j++){int a=pos[cpDst[g1][o[w[j]]]],b=pos[cpDst[g2][o[w[j]]]];for(int q=0;q<m;q++){if(w[q]==a)p1[j]=q;if(w[q]==b)p2[j]=q;}}
          for(int j=0;j<m;j++)memcpy(A+j*PG,buf+w[j]*PG,80640);
          for(int j=0;j<m;j++)orMove(A+p1[j]*PG,buf+w[j]*PG,g1);
          for(int j=0;j<m;j++)memcpy(buf+w[j]*PG,A+j*PG,80640);
          for(int j=0;j<m;j++)orMove(buf+w[p2[j]]*PG,A+j*PG,g2);}}
      for(int i=0;i<n;i++){u16*t=T+(u64)o[i]*40320;const u16*b=buf+i*PG;if(x==0)memcpy(t,b,80640);else for(int j=0;j<40320;j+=32){__m512i v=_mm512_or_si512(_mm512_loadu_si512(t+j),_mm512_loadu_si512(b+j));_mm512_storeu_si512(t+j,v);
        if(x==2)cnt+=_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,0)[0])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,0)[1])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,1)[0])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,1)[1])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,2)[0])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,2)[1])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,3)[0])+_mm_popcnt_u64(_mm512_extracti64x2_epi64(v,3)[1]);}}}}
   free(A);free(buf);}
  return cnt;}
static const u64 NH=NW*12;
static inline u64 hidx(__m128i c,__m128i e,int&bit){u64 cc=_mm_cvtsi128_si64(c),ee=_mm_cvtsi128_si64(e);u32 s=_mm_extract_epi32(e,2);bit=T3[_pext_u32(s,0x03030303)]>>1;return (u64)rank8(cc)*40320+rank8(ee);}
static Cube fromIdx(u64 w,int bit){Cube c=ident();memcpy(c.cp,P8[w/40320],8);memcpy(c.ep,P8[w%40320],8);int s=bit*2;if(odd(S4[s],4)!=(bool)(podd[w/40320]^podd[w%40320]))s++;for(int j=0;j<4;j++)c.ep[8+j]=8+S4[s][j];return c;}

// ---- depth-first search for all s with (root)·s in H and exactly L moves
static __m128i mc[48],me[48];
struct Suf{__m128i c,e;};static vector<Suf> suf;static vector<array<u8,3>> sufW;static const int KS=3;
static vector<u32> sufKey,sufBeg;static u32 hmask;static vector<u32>hkey;static vector<int>hval; // coordinate -> suffix list, by first axis
static vector<u32> sufA[3]; // not used in the hot path; kept per key as three sub-ranges
struct Ent{u32 b[4];};static vector<Ent> ent;
static __m128i ld(const u8*p,int n){u8 t[16];for(int i=0;i<16;i++)t[i]=i<n?p[i]:i;return _mm_loadu_si128((__m128i*)t);}
static inline u32 hsh(u32 k){return (k*2654435761u)>>14;}
static void initSearch(){for(int k=0;k<48;k++)mc[k]=ld(M[k].cp,8),me[k]=ld(M[k].ep,12);
  struct R{u32 key;int ax;Cube c;array<u8,3>w;};vector<R>v;
  // suffix word m1 m2 m3; x·m1m2m3 in H  <=>  x in H·(m1m2m3)^-1
  for(int a=0;a<48;a++)if(a&15)for(int b=0;b<48;b++)if((b&15)&&b/16!=a/16)for(int c=0;c<48;c++)if((c&15)&&c/16!=b/16){
    auto inv=[](int m){int x=m/16,p=m>>2&3,q=m&3;return x*16+((4-p)&3)*4+((4-q)&3);};
    Cube w=mul(mul(M[a],M[b]),M[c]),i=mul(mul(M[inv(c)],M[inv(b)]),M[inv(a)]);
    v.push_back({(u32)cidx(coOf(i),slOf(i),eoOf(i)),a/16,w,{(u8)a,(u8)b,(u8)c}});}
  sort(v.begin(),v.end(),[](const R&x,const R&y){return x.key!=y.key?x.key<y.key:x.ax<y.ax;});
  hkey.assign(1<<18,~0u);hval.assign(1<<18,-1);hmask=(1<<18)-1;
  for(size_t i=0;i<v.size();){size_t j=i;Ent e;for(int a=0;a<3;a++){e.b[a]=j;while(j<v.size()&&v[j].key==v[i].key&&v[j].ax==a)j++;}e.b[3]=j;u32 h=hsh(v[i].key);while(hval[h]>=0)h=(h+1)&hmask;hkey[h]=v[i].key;hval[h]=ent.size();ent.push_back(e);i=j;}
  for(auto&r:v){suf.push_back({ld(r.c.cp,8),ld(r.c.ep,12)});sufW.push_back(r.w);}}
struct Out{u16*S;u64 w[64];u16 b[64];int n;u64 total;
  void put(u64 i,int bit){_mm_prefetch((char*)(S+i),_MM_HINT_T0);w[n]=i;b[n]=1<<bit;if(++n==64)flush();}
  void flush(){for(int i=0;i<n;i++)if(!(S[w[i]]&b[i]))__atomic_fetch_or(S+w[i],b[i],__ATOMIC_RELAXED);total+=n;n=0;}};
struct Node{__m128i c,e;u32 co,sl,eo;int ax;};
static void leaf(const Node&n,u32 key,Out&o){u32 h=hsh(key);while(hkey[h]!=key){if(hval[h]<0)return;h=(h+1)&hmask;}const Ent&e=ent[hval[h]];
  for(int a=0;a<3;a++)if(a!=n.ax)for(u32 i=e.b[a];i<e.b[a+1];i++){int bit;u64 w=hidx(_mm_shuffle_epi8(n.c,suf[i].c),_mm_shuffle_epi8(n.e,suf[i].e),bit);o.put(w,bit);}}
static const int DMAX=12;
static void dfs(const Node&n,int rem,Out&o){ // rem moves left after this node, rem>KS
  u32 key[45];u8 mv[45];int c=0;
  for(int a=0;a<3;a++)if(a!=n.ax)for(int k=a*16+1;k<a*16+16;k++){u64 i=cidx(coM[k][n.co],slM[k][n.sl],eoM[k][n.eo]);_mm_prefetch((char*)(dist+i),_MM_HINT_T0);key[c]=i;mv[c++]=k;}
  for(int j=0;j<c;j++)if(dist[key[j]]<=rem-1){int k=mv[j];Node t{_mm_shuffle_epi8(n.c,mc[k]),_mm_shuffle_epi8(n.e,me[k]),coM[k][n.co],slM[k][n.sl],eoM[k][n.eo],k/16};
    if(rem-1==KS)leaf(t,key[j],o);else dfs(t,rem-1,o);}}
static Node mkNode(const Cube&c,int ax){return Node{ld(c.cp,8),ld(c.ep,12),(u32)coOf(c),(u32)slOf(c),(u32)eoOf(c),ax};}
// add all words of exactly L>=0 moves from the roots; first move not on axis ax (ax=-1: any)
static u64 addLevel(const vector<Cube>&roots,int ax,int L,u16*S){u64 tot=0;
  bool any=false;for(auto&r:roots)any|=dist[cidx(coOf(r),slOf(r),eoOf(r))]<=L;if(!any)return 0;
  if(L<=KS+1){Out o{S};o.n=0;o.total=0; // short words: plain enumeration
    struct F{Cube c;int a,l;};for(auto&r:roots){vector<F>q{{r,ax,-1}};for(int l=0;l<L;l++){vector<F>z;for(auto&f:q)for(int k=0;k<48;k++)if((k&15)&&k/16!=f.a)z.push_back({mul(f.c,M[k]),k/16,k});q.swap(z);}
      for(auto&f:q)if(coOf(f.c)==0&&eoOf(f.c)==0&&slOf(f.c)==slOf(ident())){int bit;u64 w=hidx(ld(f.c.cp,8),ld(f.c.ep,12),bit);o.put(w,bit);}}
    o.flush();return o.total;}
  vector<Node>q;for(auto&r:roots)q.push_back(mkNode(r,ax));int pre=min(2,L-KS-1);
  for(int l=0;l<pre;l++){vector<Node>z;for(auto&n:q)for(int k=0;k<48;k++)if((k&15)&&k/16!=n.ax){Node t{_mm_shuffle_epi8(n.c,mc[k]),_mm_shuffle_epi8(n.e,me[k]),coM[k][n.co],slM[k][n.sl],eoM[k][n.eo],k/16};if(dist[cidx(t.co,t.sl,t.eo)]<=L-l-1)z.push_back(t);}q.swap(z);}
  #pragma omp parallel reduction(+:tot)
  {Out o;o.S=S;o.n=0;o.total=0;
   #pragma omp for schedule(dynamic,16)
   for(size_t i=0;i<q.size();i++)dfs(q[i],L-pre,o);
   o.flush();tot+=o.total;}
  return tot;}
static u16*bitsA,*bitsB,*bitsC; // C keeps the bitmap of level limit-4
static void clearBits(u16*p){
  #pragma omp parallel for
  for(int i=0;i<40320;i++)memset(p+(u64)i*40320,0,80640);}
static u64 countBits(const u16*T){u64 c=0;const u64*t=(const u64*)T;
  #pragma omp parallel for reduction(+:c)
  for(u64 i=0;i<NW/4;i++)c+=__builtin_popcountll(t[i]);return c;}
static void initAll(){initMoves();initCoords();initRanks();initSweeps();initOrb();initDist("dist.bin");initSearch();bitsA=(u16*)big(NW*2+4096);bitsB=(u16*)big(NW*2+4096);bitsC=(u16*)big(NW*2+4096);}
// owner's word format: axis 0 = R,L ; 1 = U,D ; 2 = F,B
static int moveOf(int ax,int a,int b){CHECK(ax>=0&&ax<3&&a>=0&&a<4&&b>=0&&b<4&&(a||b));return ax==0?32+b*4+a:ax==1?a*4+b:16+a*4+b;}
static int axisOf(int ax){return ax==0?2:ax==1?0:1;}
// Searches all words of 0..D moves, then sweeps on (one more move per sweep) until full or limit. Returns level reached or -1; left = open bits, cur = final bitmap.
static u64 wordCap=~0ull; // stop searching once one level gives more words than this, and sweep from there
static int runBlock(const vector<Cube>&roots,int ax,int&D,int limit,u64&left,u16*&cur,bool verb,vector<u64>*cnt=0){
  u16*S=bitsA,*T=bitsB;clearBits(S);u64 n=0;
  for(int l=0;l<=limit;l++){double t=now();
    if(l>D){n=sweep(S,T);swap(S,T);}
    double t1=now();u64 w=0;if(l<=D){w=addLevel(roots,ax,l,S);if(w>wordCap)D=l;if(l==D)n=countBits(S);}
    if(verb)fprintf(stderr,"  level %d: %llu of %llu  open %llu  words %llu  sweep %.2fs search %.2fs\n",l,(unsigned long long)n,(unsigned long long)NH,(unsigned long long)(NH-n),(unsigned long long)w,t1-t,now()-t1);
    if(cnt)cnt->push_back(n);
    if(l==limit-4){
      #pragma omp parallel for
      for(int i=0;i<40320;i++)memcpy(bitsC+(u64)i*40320,S+(u64)i*40320,80640);}
    if(n==NH){left=0;cur=S;return l;}}
  left=NH-n;cur=S;return -1;}

// ---- direct solver for single positions, used for leftovers and for sampling. Every answer is replayed.
static const int NEAR=7;static vector<u64> nt;static u64 nmask; // hash of the elements of H within NEAR H-moves: (index*12+bit)<<4|distance
static inline u64 nh(u64 k){return (k*0x9E3779B97F4A7C15ull)>>38;}
static int nearDist(u64 k){for(u64 h=nh(k);;h=(h+1)&nmask){if(nt[h]==~0ull)return 99;if(nt[h]>>4==k)return nt[h]&15;}}
static void initNear(){nt.assign(1u<<26,~0ull);nmask=(1u<<26)-1;vector<Cube>f{ident()},g;u64 tot=0;
  auto key=[](const Cube&c){int b;u64 w=hidx(ld(c.cp,8),ld(c.ep,12),b);return w*12+b;};
  auto ins=[&](u64 k,int d){for(u64 h=nh(k);;h=(h+1)&nmask){if(nt[h]==~0ull){nt[h]=k<<4|d;return true;}if(nt[h]>>4==k)return false;}};
  ins(key(f[0]),0);fprintf(stderr,"H-moves only:");
  for(int d=1;d<=NEAR;d++){g.clear();for(auto&c:f)for(int k=0;k<48;k++)if((k&15)&&inHmove(k)){Cube x=mul(c,M[k]);if(ins(key(x),d))g.push_back(x);}f.swap(g);tot+=f.size();CHECK(tot<(1u<<25));fprintf(stderr," %zu",f.size());}fprintf(stderr,"\n");}
static Cube inverse(const Cube&x){Cube r;for(int i=0;i<8;i++){r.cp[x.cp[i]]=i;r.co[x.cp[i]]=(3-x.co[i])%3;}for(int i=0;i<12;i++){r.ep[x.ep[i]]=i;r.eo[x.ep[i]]=x.eo[i];}return r;}
static bool toH(const Cube&c,int ax,int rem,int L,vector<int>&path){
  if(rem==0){if(coOf(c)||eoOf(c)||slOf(c)!=slOf(ident()))return false;int b;u64 k=hidx(ld(c.cp,8),ld(c.ep,12),b)*12+b;int d=nearDist(k);if((int)path.size()+d>L)return false;
    Cube x=c;while(d){bool ok=false;for(int m=0;m<48&&!ok;m++)if((m&15)&&inHmove(m)){Cube y=mul(x,M[m]);u64 w=hidx(ld(y.cp,8),ld(y.ep,12),b)*12+b;if(nearDist(w)==d-1){x=y;path.push_back(m);d--;ok=true;}}CHECK(ok);}
    return true;}
  int co=coOf(c),sl=slOf(c),eo=eoOf(c);
  for(int k=0;k<48;k++)if((k&15)&&k/16!=ax&&dist[cidx(coM[k][co],slM[k][sl],eoM[k][eo])]<=rem-1){path.push_back(k);if(toH(mul(c,M[k]),k/16,rem-1,L,path))return true;path.pop_back();}
  return false;}
// find a word of at most L moves that solves p; true if found (path holds it)
static bool solve(const Cube&p,int L,int dmax,vector<int>&path){for(int d=0;d<=min(L,dmax);d++){path.clear();if(toH(p,-1,d,L,path))return true;}return false;}
static bool isIdent(const Cube&c){Cube e=ident();return !memcmp(&c,&e,sizeof e);}
// the same position seen along another axis (whole cube turned); moves are renamed by turnMove
static Cube turnCube(const Cube&p){u8 a[24],b[24],x[24],y[24];Cube r;
  for(int i=0;i<8;i++)for(int j=0;j<3;j++)a[i*3+(j+p.co[i])%3]=p.cp[i]*3+j;for(int i=0;i<12;i++)for(int j=0;j<2;j++)b[i*2+(j^p.eo[i])]=p.ep[i]*2+j;
  for(int i=0;i<24;i++)x[RC[i]]=RC[a[i]],y[RE[i]]=RE[b[i]];
  for(int i=0;i<8;i++)for(int k=0;k<3;k++)if(x[i*3+k]%3==0)r.cp[i]=x[i*3+k]/3,r.co[i]=k;for(int i=0;i<12;i++)for(int k=0;k<2;k++)if(y[i*2+k]%2==0)r.ep[i]=y[i*2+k]/2,r.eo[i]=k;return r;}
static int turnMove(int m){int x=m/16,t[2]={m>>2&3,m&3},r=0;for(int j=0;j<2;j++){int g=RF[2*x+j];r=(r&15)|(g/2)*16|(g&1?t[j]:t[j]<<2);}return r;}
static int invMove(int m){int x=m/16,p=m>>2&3,q=m&3;return x*16+((4-p)&3)*4+((4-q)&3);}
struct Find{int room;u8 st[24];int n;Cube end;bool ok;}; // room = moves allowed inside H
static bool ffind(const Node&n,int rem,Find&F){
  if(rem==KS){u32 key=cidx(n.co,n.sl,n.eo),h=hsh(key);while(hkey[h]!=key){if(hval[h]<0)return false;h=(h+1)&hmask;}const Ent&e=ent[hval[h]];
    for(int a=0;a<3;a++)if(a!=n.ax)for(u32 i=e.b[a];i<e.b[a+1];i++){int b;u64 w=hidx(_mm_shuffle_epi8(n.c,suf[i].c),_mm_shuffle_epi8(n.e,suf[i].e),b);if(nearDist(w*12+b)<=F.room){for(int j=0;j<3;j++)F.st[F.n+j]=sufW[i][j];F.n+=3;return true;}}
    return false;}
  u32 key[45];u8 mv[45];int c=0;
  for(int a=0;a<3;a++)if(a!=n.ax)for(int k=a*16+1;k<a*16+16;k++){u64 i=cidx(coM[k][n.co],slM[k][n.sl],eoM[k][n.eo]);_mm_prefetch((char*)(dist+i),_MM_HINT_T0);key[c]=i;mv[c++]=k;}
  for(int j=0;j<c;j++)if(dist[key[j]]<=rem-1){int k=mv[j];Node t{_mm_shuffle_epi8(n.c,mc[k]),_mm_shuffle_epi8(n.e,me[k]),coM[k][n.co],slM[k][n.sl],eoM[k][n.eo],k/16};
    F.st[F.n++]=k;if(ffind(t,rem-1,F))return true;F.n--;}
  return false;}
// some root·s = w with |s|<=L ? which = index of the root. Each root is tried along three axes and inverted. Every answer is replayed.
static bool reach(const vector<Cube>&roots,const Cube&w,int L,int dmax,int&which,vector<int>&path){Cube wi=inverse(w);
  auto good=[&](size_t r,const vector<int>&p){Cube x=mul(wi,roots[r]);for(int m:p)x=mul(x,M[m]);return isIdent(x)&&(int)p.size()<=L;};
  for(int d=0;d<=min(L,3);d++)for(size_t r=0;r<roots.size();r++){path.clear();if(toH(mul(wi,roots[r]),-1,d,L,path)){CHECK(good(r,path));which=r;return true;}}
  // v=0 (same axis, not inverted) comes last: detour() has already covered nearly all of it
  for(int pass=0;pass<2;pass++)for(int d=4;d<=min(L,dmax);d++)for(int v=pass?0:1;v<(pass?1:6);v++)for(size_t r=0;r<roots.size();r++){Cube p=mul(wi,roots[r]);if(v&1)p=inverse(p);for(int i=0;i<v/2;i++)p=turnCube(p);
    Node n=mkNode(p,-1);if(dist[cidx(n.co,n.sl,n.eo)]>d)continue;Find F;F.room=min(L-d,NEAR);F.n=0;if(!ffind(n,d,F))continue;
    path.assign(F.st,F.st+F.n);Cube x=p;for(int m:path)x=mul(x,M[m]);int b;auto nd=[&](const Cube&c){u64 u=hidx(ld(c.cp,8),ld(c.ep,12),b);return nearDist(u*12+b);};int q=nd(x);
    while(q){bool ok=false;for(int m=0;m<48&&!ok;m++)if((m&15)&&inHmove(m)){Cube y=mul(x,M[m]);if(nd(y)==q-1){x=y;path.push_back(m);q--;ok=true;}}CHECK(ok);}
    CHECK(isIdent(x));for(int i=0;i<(3-v/2)%3;i++)for(int&m:path)m=turnMove(m);if(v&1){reverse(path.begin(),path.end());for(int&m:path)m=invMove(m);}
    CHECK(good(r,path));which=r;return true;}
  return false;}

// Elements of H reached from the solved state by at most four moves (any faces). If w·t is within limit-4 for such a t, then w is within limit.
static vector<pair<__m128i,__m128i>> det;
static void initDetours(){vector<Cube>f{ident()},hit;vector<int>ax{-1};
  for(int l=1;l<=4;l++){vector<Cube>g;vector<int>ga;for(size_t i=0;i<f.size();i++)for(int k=0;k<48;k++)if((k&15)&&k/16!=ax[i]){int d=dist[cidx(coM[k][coOf(f[i])],slM[k][slOf(f[i])],eoM[k][eoOf(f[i])])];if(d>4-l)continue;Cube x=mul(f[i],M[k]);if(!d)hit.push_back(x);if(l<4)g.push_back(x),ga.push_back(k/16);}f.swap(g);ax.swap(ga);}
  auto lt=[](const Cube&x,const Cube&y){return memcmp(&x,&y,sizeof x)<0;};sort(hit.begin(),hit.end(),lt);hit.erase(unique(hit.begin(),hit.end(),[](const Cube&x,const Cube&y){return !memcmp(&x,&y,sizeof x);}),hit.end());
  for(auto&x:hit)CHECK(!coOf(x)&&!eoOf(x)&&slOf(x)==slOf(ident()));u32 z=7;for(size_t i=hit.size()-1;i>0;i--){z=z*1664525+1013904223;swap(hit[i],hit[(z>>4)%(i+1)]);}
  for(auto&x:hit)det.push_back({ld(x.cp,8),ld(x.ep,12)});fprintf(stderr,"detours %zu\n",det.size());}
static bool detour(const Cube&w){__m128i c=ld(w.cp,8),e=ld(w.ep,12);u64 ix[16];int b[16];
  for(size_t i=0;i<det.size();i+=16){int n=min<size_t>(16,det.size()-i);for(int j=0;j<n;j++){ix[j]=hidx(_mm_shuffle_epi8(c,det[i+j].first),_mm_shuffle_epi8(e,det[i+j].second),b[j]);_mm_prefetch((char*)(bitsC+ix[j]),_MM_HINT_T0);}
    for(int j=0;j<n;j++)if(bitsC[ix[j]]>>b[j]&1)return true;}return false;}
