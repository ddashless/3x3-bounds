// Positions whose 6 views (3 axes, position and inverse) all lie in open cosets.
// Forward views: the three twist coordinates depend on 70*3^7 corner classes, the three flip/slice coordinates on 34650*2^11 edge classes.
#pragma once
#include "posq.h"
static u64 (*VB[3])[495][32]; // VB[view][twist][slice of that view] = 2048 bits over the common flip index
static u32 FMAP[3][2048];     // common flip index -> flip index of the view, up to an xor that depends on the arrangement
struct Arr{u16 s[3];u16 x[3];u8 ty[12];};static vector<Arr> ARR; // slice coordinate and flip xor per view; ty[position]=type of the piece there
struct Ccl{u16 t[3];u8 cs[8],co[8];};static vector<Ccl> CCL; // a corner class with one sample
static int etype(int e){for(int a=0;a<3;a++)if(EP[e][a]==0)return a;return -1;} // axis with zero coordinate
static St mkst(const CB&x){St s;for(int i=0;i<16;i++){s.e[i]=i<12?x.e[i]:i;s.eo[i]=i<12?x.eo[i]:0;s.c[i]=i<8?x.c[i]:i;s.co[i]=i<8?x.co[i]:0;}return s;}
static bool isopen(const u8*cov,u64 k){return !(cov[k>>3]>>(k&7)&1);}
static void initjoin(const u8*cov){
  // edge classes
  vector<int> tp[3];for(int e=0;e<12;e++)tp[etype(e)].push_back(e);
  auto fsv=[&](const CB&x,int c){St s=mkst(x);u32 fs,t;coordc(s,c,fs,t);return fs;};auto tv=[&](const CB&x,int c){St s=mkst(x);u32 fs,t;coordc(s,c,fs,t);return t;};
  auto withflip=[&](CB x,int f){int q=0;u8 bypos[12];for(int i=10;i>=0;i--){bypos[i]=f&1;q^=f&1;f>>=1;}bypos[11]=q;for(int p=0;p<12;p++)x.eo[p]=bypos[x.e[p]];return x;}; // common index = flips by position in frame 0
  CB I=idc();for(int c=0;c<3;c++){u32 b=fsv(withflip(I,0),c)&2047;for(int f=0;f<2048;f++)FMAP[c][f]=(fsv(withflip(I,f),c)&2047)^b;}
  array<u8,12> ty;for(int i=0;i<12;i++)ty[i]=i/4;do{CB x=idc();int n[3]={0,0,0};for(int p=0;p<12;p++){int e=tp[ty[p]][n[ty[p]]++];x.e[e]=p;}Arr a;memcpy(a.ty,ty.data(),12);x=withflip(x,0);
      for(int c=0;c<3;c++){u32 fs=fsv(x,c);a.s[c]=fs>>11;a.x[c]=fs&2047;}ARR.push_back(a);}while(next_permutation(ty.begin(),ty.end()));
  // xor given in the view's index; turn it into the common index
  u16 inv[3][2048];for(int c=0;c<3;c++)for(int f=0;f<2048;f++)inv[c][FMAP[c][f]]=f;for(auto&a:ARR)for(int c=0;c<3;c++)a.x[c]=inv[c][a.x[c]];
  for(int c=0;c<3;c++){VB[c]=(u64(*)[495][32])big<u64>(2187ull*495*32);
    #pragma omp parallel for schedule(dynamic,8)
    for(int s=0;s<495;s++)for(int f=0;f<2048;f++){u32 g=FMAP[c][f];for(int t=0;t<2187;t++)if(isopen(cov,((u64)s*2048+g)*2187+t))__atomic_fetch_or(&VB[c][t][s][f>>6],1ull<<(f&63),__ATOMIC_RELAXED);}}
  // corner classes
  set<array<u16,3>> seen;vector<int> P[2];for(int i=0;i<8;i++)P[(CP[i][0]*CP[i][1]*CP[i][2]>0)].push_back(i);
  for(int m=0;m<256;m++)if(__builtin_popcount(m)==4)for(int tw_=0;tw_<2187;tw_++){CB x=idc();int a=0,b=0;for(int p=0;p<8;p++){int e=(m>>p&1)?P[1][a++]:P[0][b++];x.c[e]=p;}int q=0,t=tw_;u8 o[8];for(int i=6;i>=0;i--){o[i]=t%3;q+=o[i];t/=3;}o[7]=(3-q%3)%3;for(int e=0;e<8;e++)x.co[e]=o[x.c[e]];
      Ccl k;for(int c=0;c<3;c++)k.t[c]=tv(x,c);seen.insert({k.t[0],k.t[1],k.t[2]});for(int i=0;i<8;i++)k.cs[i]=x.c[i],k.co[i]=x.co[i];CCL.push_back(k);}
  printf("edge arrangements %zu, corner classes %zu (distinct twist triples %zu)\n",ARR.size(),CCL.size(),seen.size());}
// 2048-bit vector with index xored by x
struct XT{__m512i q;__m512i b;int hi;};
static XT XTB[2048];static void initxor(){for(int x=0;x<2048;x++){XT&t=XTB[x];alignas(64) u8 p[64];for(int i=0;i<64;i++)p[i]=i^((x>>3)&63);t.q=_mm512_load_si512(p);u64 m=0;int l=x&7;for(int i=0;i<8;i++)m|=(u64)(1u<<(i^l))<<(8*(7-i));t.b=_mm512_set1_epi64(m);t.hi=x>>9;}}
static inline __m512i xl(const u64*v,int k,const XT&t){return _mm512_gf2p8affine_epi64_epi8(_mm512_permutexvar_epi8(t.q,_mm512_loadu_si512(v+8*(k^t.hi))),t.b,0);}
