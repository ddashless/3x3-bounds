// Individual positions: is a^-1 x^-1 b within 15 ATM turns for some a in {1 + the 15 turns of one axis}?
// For p=a^-1 x^-1 b, look at p^-1 and p, turned so that each axis plays the role of U/D. Walk phase-1 words of r turns, then test a (15-r)-turn table of H.
#pragma once
#include "eng.h"
static V turn3(V v,int c){for(int i=0;i<c;i++)v=V{v[2],v[0],v[1]};return v;}
static CB conj3(const CB&x,int c){CB r;auto F=[&](V v){return turn3(v,c);};auto I=[&](V v){return turn3(v,(3-c)%3);};
  for(int p=0;p<8;p++){int q=find_(CP,F(CP[p]));int k=find_(cfac(CP[p]),I(cfac(CP[q])[0]));V to=cfac(CP[x.c[p]])[(k+x.co[p])%3];r.c[q]=find_(CP,F(CP[x.c[p]]));r.co[q]=find_(cfac(CP[r.c[q]]),F(to));}
  for(int p=0;p<12;p++){int q=find_(EP,F(EP[p]));int k=find_(efac(EP[p]),I(efac(EP[q])[0]));V to=efac(EP[x.e[p]])[k^x.eo[p]];r.e[q]=find_(EP,F(EP[x.e[p]]));r.eo[q]=find_(efac(EP[r.e[q]]),F(to));}return r;}
// per axis: contribution of "piece p at position q with orientation o" to the three coordinates (twist adds, flip and slice bits or)
static u32 cC[3][8][8][3],cE[3][12][12][2];static u8 mvc[3][45];static u8 sgP[3][32],sgI[3][32];static u16 GEI[2][20160];
static void initpos(){for(int c=0;c<3;c++){
    for(int m=0;m<45;m++){CB y=conj3(AX[m].m,c);int k=-1;for(int q=0;q<45;q++){auto&g=AX[q].m;if(g.c==y.c&&g.co==y.co&&g.e==y.e&&g.eo==y.eo)k=q;}if(k<0)abort();mvc[c][m]=k;}
    for(int p=0;p<8;p++)sgP[c][16+p]=find_(CP,turn3(CP[p],c));for(int p=0;p<12;p++)sgP[c][p]=find_(EP,turn3(EP[p],c));for(int p=12;p<16;p++)sgP[c][p]=p;for(int p=24;p<32;p++)sgP[c][p]=p-16;
    for(int p=0;p<16;p++)sgI[c][sgP[c][p]]=p;for(int p=16;p<32;p++)sgI[c][16+sgP[c][p]]=p<24?p-16:p-16;
    int pw[8]={729,243,81,27,9,3,1,0};
    for(int p=0;p<8;p++)for(int q=0;q<8;q++)for(int o=0;o<3;o++){CB x=idc();swap(x.c[p],x.c[q]);x.co[p]=o;CB y=conj3(x,c);int P=sgP[c][16+p];cC[c][p][q][o]=pw[y.c[P]]*y.co[P];}
    for(int p=0;p<12;p++)for(int q=0;q<12;q++)for(int o=0;o<2;o++){CB x=idc();swap(x.e[p],x.e[q]);x.eo[p]=o;CB y=conj3(x,c);int P=sgP[c][p];int Q=y.e[P];cE[c][p][q][o]=(Q<11&&y.eo[P]?1u<<(10-Q):0)|(P>=8?1u<<(16+Q):0);}}
  for(int i=0;i<NC;i++)GEI[par[i]][GIX[i]]=i;}
struct St{u8 e[16],c[16],eo[16],co[16];};
static inline void coordc(const St&s,int c,u32&fs,u32&t){u32 a=0,b=0;for(int i=0;i<8;i++)a+=cC[c][i][s.c[i]][s.co[i]];for(int i=0;i<12;i++)b|=cE[c][i][s.e[i]][s.eo[i]];fs=c4i[b>>16]*2048+(b&2047);
  t=a;}
static inline __m256i conjp(const St&s,int c){__m256i p=_mm256_loadu_si256((const __m256i*)s.e),P=_mm256_loadu_si256((const __m256i*)sgP[c]),I=_mm256_loadu_si256((const __m256i*)sgI[c]);return _mm256_shuffle_epi8(P,_mm256_shuffle_epi8(p,I));}
static St mkst0(const CB&x){St s;for(int i=0;i<16;i++){s.e[i]=i<12?x.e[i]:i;s.eo[i]=i<12?x.eo[i]:0;s.c[i]=i<8?x.c[i]:i;s.co[i]=i<8?x.co[i]:0;}return s;}
struct PN{__m256i p;u32 fs;u32 id;u16 t;u8 last;};
static vector<u64> HTB;static u64 HTM_;static inline u64 hh(u64 k){return (k*0x9E3779B97F4A7C15ull>>32)&HTM_;}
struct Pos{int SB;vector<u8>*ok;static const int W=256;vector<vector<PN>> buf;u64 lx[W];u32 li[W];int ln=0;u64 nl=0;Pos(int s,vector<u8>*o):SB(s),ok(o),buf(16,vector<PN>(W+64)){}
  void flush(){for(int i=0;i<ln;i++){u64 h=hh(lx[i]);while(HTB[h]!=~0ull&&HTB[h]>>4!=lx[i])h=(h+1)&HTM_;if(HTB[h]!=~0ull&&(int)(HTB[h]&15)<=SB)(*ok)[li[i]]=1;}nl+=ln;ln=0;}
  inline void leaf(__m256i p,u32 id){u64 x=leafidx(p);_mm_prefetch((const char*)&HTB[hh(x)],_MM_HINT_T0);lx[ln]=x;li[ln++]=id;if(ln==W)flush();}
  void run(const PN*nd,int n,int r){u64 ei[W];int si[W];for(int i=0;i<n;i++){u32 xx=fsx[nd[i].fs];int s=xx&15;si[i]=s;ei[i]=(u64)(xx>>4)*2187+tws[s][nd[i].t];_mm_prefetch((char*)&ET[ei[i]],_MM_HINT_T0);}
    auto&o=buf[r];int k=0;for(int i=0;i<n;i++){Entry&E=ET[ei[i]];unsigned __int128 v=E.w[0]|(unsigned __int128)E.w[1]<<32|(unsigned __int128)E.w[2]<<64;int d=(int)(v>>90);if(d>r)continue;const u64 M45=(1ull<<45)-1;u64 m=r==d?(u64)v&M45:r==d+1?(u64)(v>>45)&M45:M45;int s=si[i];m&=nxtc[s][nd[i].last];
      if(r==1){m&=~hc[s];while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;leaf(_mm256_shuffle_epi8(MP[j],nd[i].p),nd[i].id);}continue;}
      while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;int g=GX[j];PN&q=o[k++];q.p=_mm256_shuffle_epi8(MP[j],nd[i].p);int f=nd[i].fs;q.fs=ST[g][f>>11]*2048+FT[g][f&2047];q.t=TT[g][nd[i].t];q.last=lastup[nd[i].last][j];q.id=nd[i].id;_mm_prefetch((char*)&fsx[q.fs],_MM_HINT_T0);if(k==W){run(o.data(),W,r-1);k=0;}}}
    if(k)run(o.data(),k,r-1);}
};
static vector<u64> listzero(const u8*a){vector<vector<u64>> v(omp_get_max_threads());
  #pragma omp parallel for schedule(static)
  for(u64 k=0;k<NB/8;k++){u64 w=~((const u64*)a)[k];auto&o=v[omp_get_thread_num()];while(w){o.push_back(k*64+__builtin_ctzll(w));w&=w-1;}}
  vector<u64> r;for(auto&o:v){r.insert(r.end(),o.begin(),o.end());vector<u64>().swap(o);}return r;}
static inline void unbit(u64 i,u8*e,u8*c){u64 row=i/(ROW*8);int g=i%(ROW*8);int z=row/NC,cr=row%NC;static u8 z4[24][4];static bool init=[]{array<u8,4> p{0,1,2,3};do{int k=rk4[p[0]|p[1]<<2|p[2]<<4|p[3]<<6];for(int j=0;j<4;j++)z4[k][j]=p[j];}while(next_permutation(p.begin(),p.end()));return true;}();(void)init;
  static u8 pz[24];static bool in2=[]{for(int k=0;k<24;k++){int o=0;for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)o^=z4[k][b]<z4[k][a];pz[k]=o;}return true;}();(void)in2;
  memcpy(c,&PC[cr],8);memcpy(e,&PC[GEI[par[cr]^pz[z]][g]],8);for(int j=0;j<4;j++)e[8+j]=8+z4[z][j];}
// One pass: every listed b, member turn a (45 = none), axis c, direction inv, words of exactly r turns, table = H within SB turns. Removes solved entries.
static u64 pass(vector<u64>&L,const CB&x,int a,int c,int inv,int r,int SB){vector<u8> ok(L.size(),0);CB gx=x;if(a<45)gx=mulc(x,AX[a].m);CB gi=invc(gx);u64 nl=0;
  #pragma omp parallel reduction(+:nl)
  {Pos P(SB,&ok);vector<PN> o(Pos::W);
   #pragma omp for schedule(dynamic,64)
   for(size_t b0=0;b0<L.size();b0+=Pos::W){int n=min<size_t>(Pos::W,L.size()-b0);for(int i=0;i<n;i++){u8 be[12],bc[8];unbit(L[b0+i],be,bc);St s;
       if(inv){for(int k=0;k<8;k++){s.c[k]=bc[gi.c[k]];s.co[k]=gi.co[k];}for(int k=0;k<12;k++){s.e[k]=be[gi.e[k]];s.eo[k]=gi.eo[k];}} // p
       else{for(int k=0;k<8;k++){s.c[bc[k]]=gx.c[k];s.co[bc[k]]=gx.co[k];}for(int k=0;k<12;k++){s.e[be[k]]=gx.e[k];s.eo[be[k]]=gx.eo[k];}} // p^-1
       for(int k=12;k<16;k++)s.e[k]=k;for(int k=8;k<16;k++)s.c[k]=k;PN&q=o[i];u32 t;coordc(s,c,q.fs,t);q.t=t;q.p=conjp(s,c);q.id=b0+i;q.last=45;_mm_prefetch((char*)&fsx[q.fs],_MM_HINT_T0);}
     P.run(o.data(),n,r);P.flush();}
   nl+=P.nl;}
  size_t k=0;for(size_t i=0;i<L.size();i++)if(!ok[i])L[k++]=L[i];u64 s=L.size()-k;L.resize(k);(void)nl;return s;}
