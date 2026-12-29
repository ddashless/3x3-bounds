// The cover, stored per symmetry class of cosets: PAR[e] = turn (in the frame of the class representative) to a coset one turn nearer a hub, HUB for a hub, OPEN if farther than 4.
#pragma once
#include "hub.h"
static const u8 OPEN=255,HUBC=254;static u8*PAR;static u64 NE;static vector<u32> REPS;static vector<pair<u64,int>> PLAN;
struct Own{int g,j,s;};static unordered_map<u32,Own> OWN; // hub class -> one plan member and the symmetry that carries its coset to the representative
static inline u32 eidx(u64 fs,u32 t,int&s){u32 x=fsx[fs];s=x&15;return (x>>4)*2187+tws[s][t];}
static inline void stepc(u32&fs,u32&t,int j){int g=GX[j];fs=ST[g][fs>>11]*2048+FT[g][fs&2047];t=TT[g][t];}
static void initpar(const char*plan){{ifstream f(plan);u64 a;int b;while(f>>a>>b)PLAN.push_back({a,b});}if(PLAN.empty())abort();NOGEN=true;initcomp8(8);NE=(u64)ncls*2187;REPS.resize(ncls);for(u32 z=0;z<495*2048;z++)if(fss[z]==0)REPS[fsc[z]]=z;for(u32 z=0;z<ncls;z++)if(fsx[REPS[z]]!=z*16)abort();for(int j=0;j<NG;j++)if(minv[0][j]!=j)abort();
  PAR=big<u8>(NE);memset(PAR,OPEN,NE);
  for(size_t g=0;g<PLAN.size();g++){CB x=rep(PLAN[g].first);int ax=PLAN[g].second;for(int j=0;j<16;j++){CB y=j?mulc(x,AX[ax*15+j-1].m):x;for(int s=0;s<16;s++){CB z=conj(y,s);u32 fs=sl(z)*2048+fl(z),t=tw(z);int q;u32 e=eidx(fs,t,q);if(q)continue;if(PAR[e]==HUBC)continue;PAR[e]=HUBC;OWN[e]=Own{(int)g,j,s};}}}
  u64 n=OWN.size();printf("plan %zu groups, hub classes %lu\n",PLAN.size(),n);u8*dep=big<u8>(NE);memset(dep,99,NE);for(auto&o:OWN)dep[o.first]=0;
  for(int d=1;d<=4;d++){u64 add=0;
    #pragma omp parallel for schedule(dynamic,64) reduction(+:add)
    for(u32 z=0;z<ncls;z++)for(u32 t=0;t<2187;t++){u64 e=(u64)z*2187+t;if(dep[e]!=99)continue;for(int j=0;j<NG;j++){u32 f=REPS[z],tt=t;stepc(f,tt,j);int s;if(__atomic_load_n(&dep[eidx(f,tt,s)],__ATOMIC_RELAXED)==d-1){__atomic_store_n(&dep[e],(u8)d,__ATOMIC_RELAXED);PAR[e]=j;add++;break;}}}
    printf("depth %d: %lu classes\n",d,add);}
  munmap(dep,NE);}
static u64 opencount(u8*cov){u64 n=0; // cosets not covered; cov gets a 1 bit for each covered one
  #pragma omp parallel for schedule(static) reduction(+:n)
  for(u32 w=0;w<495*2048/64;w++){for(u32 fs=w*64;fs<w*64+64;fs++)for(u32 t=0;t<2187;t++){int s;bool o=PAR[eidx(fs,t,s)]==OPEN;n+=o;if(cov&&!o){u64 k=(u64)fs*2187+t;__atomic_fetch_or(&cov[k>>3],1<<(k&7),__ATOMIC_RELAXED);}}}
  return n;}
// Walk from coset (fs,t) to its hub. P (piece -> position) goes along. Ends with the hub class, P in the representative's frame.
struct Ch{u32 e;int s,n;u8 mv[4];};
static inline Ch chase(u32 fs,u32 t,__m256i*P){Ch r;r.n=0;for(;;){r.e=eidx(fs,t,r.s);u8 m=PAR[r.e];if(m==HUBC)break;if(m==OPEN||r.n==4)abort();int j=minv[r.s][m];stepc(fs,t,j);r.mv[r.n++]=j;if(P)*P=_mm256_shuffle_epi8(MP[j],*P);}
  if(P)*P=_mm256_shuffle_epi8(SG[r.s],_mm256_shuffle_epi8(*P,SGI[r.s]));return r;}
static inline u64 keyp(__m256i y,u32 e){alignas(32) u64 k[4];_mm256_store_si256((__m256i*)k,y);u64 h=(k[0]+e*0x9E3779B97F4A7C15ull)*0xD6E8FEB86659FD93ull;h^=h>>32;h=(h+(k[1]&0xffffffff)*0xC2B2AE3D27D4EB4Full)*0xBF58476D1CE4E5B9ull;h^=h>>29;h=(h+k[2])*0x94D049BB133111EBull;return (h^h>>31)|1;}
static __m256i permv(const CB&x){u8 b[32];for(int j=0;j<16;j++)b[j]=j<12?x.e[j]:j;for(int j=0;j<16;j++)b[16+j]=j<8?x.c[j]:j;return _mm256_loadu_si256((__m256i*)b);}
// Group elements within 4 turns, with a transition table
static vector<CB> WE;static vector<array<u32,18>> WN;static vector<u8> WD;
static void initwords(){auto key=[](const CB&x){string k;for(int i=0;i<8;i++)k.push_back(x.c[i]*3+x.co[i]);for(int i=0;i<12;i++)k.push_back(x.e[i]*2+x.eo[i]);return k;};unordered_map<string,u32> M;WE={idc()};WD={0};M[key(WE[0])]=0;size_t a=0;
  for(int d=1;d<=4;d++){size_t b=WE.size();WN.resize(b);for(size_t i=a;i<b;i++)for(int j=0;j<NG;j++){CB y=mulc(WE[i],AX[GX[j]].m);auto it=M.emplace(key(y),(u32)WE.size());if(it.second){WE.push_back(y);WD.push_back(d);}WN[i][j]=it.first->second;}a=b;}}
static u64 HSM;static u64*SPH;static void hsinit(u64 n){u64 c=1024;while(c<n*2)c*=2;SPH=big<u64>(c);HSM=c-1;}
static void hsput(u64 k){u64 h=k>>20&HSM;for(;;){u64 z=0;if(__atomic_compare_exchange_n(&SPH[h],&z,k,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED)||z==k)return;h=(h+1)&HSM;}}
static inline bool hshas(u64 k){u64 h=k>>20&HSM;while(SPH[h]){if(SPH[h]==k)return true;h=(h+1)&HSM;}return false;}
static CB hcb(u64 idx){u8 e[12],c[8];unbit(idx,e,c);CB h=idc();for(int i=0;i<12;i++)h.e[i]=e[i];for(int i=0;i<8;i++)h.c[i]=c[i];return h;}
static CB leftpos(int g,int j,u64 h){CB x=rep(PLAN[g].first);if(j)x=mulc(x,AX[PLAN[g].second*15+j-1].m);return mulc(invc(hcb(h)),x);}
