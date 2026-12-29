// 3x3x3 geometry. A state maps piece -> position, with orientation stored by piece; turns are appended on the right.
#pragma once
#include <bits/stdc++.h>
#include <omp.h>
#include <sys/mman.h>
#include <immintrin.h>
using namespace std;typedef uint8_t u8;typedef uint16_t u16;typedef uint32_t u32;typedef uint64_t u64;
struct CB{array<u8,8> c,co;array<u8,12> e,eo;}; // c[piece]=position; co,eo orientation of the piece
typedef array<int,3> V;
static vector<V> CP,EP; // edges 0-7 in the U/D layers, 8-11 in the middle layer
static V rot(V v,int ax,int n){int a=(ax+1)%3,b=(ax+2)%3;for(int i=0;i<(n&3);i++){int t=v[a];v[a]=v[b];v[b]=-t;}return v;} // clockwise seen from +axis
static vector<V> cfac(V p){V x{p[0],0,0},y{0,p[1],0},z{0,0,p[2]};return p[0]*p[1]*p[2]>0?vector<V>{y,x,z}:vector<V>{y,z,x};}
static vector<V> efac(V p){vector<V> f;if(p[1])f={V{0,p[1],0},p[0]?V{p[0],0,0}:V{0,0,p[2]}};else f={V{0,0,p[2]},V{p[0],0,0}};return f;}
template<class T>static int find_(const vector<T>&v,const T&x){for(size_t i=0;i<v.size();i++)if(v[i]==x)return i;abort();}
static CB mulc(const CB&a,const CB&b){CB r;for(int i=0;i<8;i++){r.c[i]=b.c[a.c[i]];r.co[i]=(a.co[i]+b.co[a.c[i]])%3;}for(int i=0;i<12;i++){r.e[i]=b.e[a.e[i]];r.eo[i]=a.eo[i]^b.eo[a.e[i]];}return r;}
static CB idc(){CB r;for(int i=0;i<8;i++){r.c[i]=i;r.co[i]=0;}for(int i=0;i<12;i++){r.e[i]=i;r.eo[i]=0;}return r;}
static CB invc(const CB&a){CB r;for(int i=0;i<8;i++){r.c[a.c[i]]=i;r.co[a.c[i]]=(3-a.co[i])%3;}for(int i=0;i<12;i++){r.e[a.e[i]]=i;r.eo[a.e[i]]=a.eo[i];}return r;}
template<class F>static CB geo(F f){CB r;for(int i=0;i<8;i++){V q=f(CP[i],CP[i]);r.c[i]=find_(CP,q);r.co[i]=find_(cfac(q),f(CP[i],cfac(CP[i])[0]));}for(int i=0;i<12;i++){V q=f(EP[i],EP[i]);r.e[i]=find_(EP,q);r.eo[i]=find_(efac(q),f(EP[i],efac(EP[i])[0]));}return r;}
struct Gen{int ax,a,b;CB m;};static vector<Gen> AX; // the 45 axis turns: a clockwise quarters of the + face, b clockwise quarters of the - face
static void initcube(){for(int y:{1,-1})for(int x:{1,-1})for(int z:{1,-1})CP.push_back({x,y,z});
  for(int y:{1,-1})for(V p:{V{1,y,0},V{-1,y,0},V{0,y,1},V{0,y,-1}})EP.push_back(p);for(int x:{1,-1})for(int z:{1,-1})EP.push_back({x,0,z});
  for(int ax=0;ax<3;ax++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a|b)AX.push_back({ax,a,b,geo([&](V p,V v){return p[ax]==1?rot(v,ax,a):p[ax]==-1?rot(v,ax,4-b):v;})});}
static int costS(const Gen&g){return (g.a==0&&(g.b&1))||(g.b==0&&(g.a&1))||(g.a+g.b==4&&(g.a&1))?1:2;} // SQTM: a + face turn with the opposite - turn is one slice turn
// phase-1 coordinates by position: twist, flip, places of the four middle edges
static int C4[495];static int c4i[4096];
static void initc4(){int n=0;for(int m=0;m<4096;m++){c4i[m]=-1;if(__builtin_popcount(m)==4){C4[n]=m;c4i[m]=n++;}}}
static int tw(const CB&s){int p[8];for(int i=0;i<8;i++)p[s.c[i]]=s.co[i];int r=0;for(int i=0;i<7;i++)r=r*3+p[i];return r;}
static int fl(const CB&s){int p[12];for(int i=0;i<12;i++)p[s.e[i]]=s.eo[i];int r=0;for(int i=0;i<11;i++)r=r*2+p[i];return r;}
static int sl(const CB&s){int m=0;for(int i=8;i<12;i++)m|=1<<s.e[i];return c4i[m];}
static CB fromtw(int t){CB s=idc();int q=0;for(int i=6;i>=0;i--){s.co[i]=t%3;q+=t%3;t/=3;}s.co[7]=(3-q%3)%3;return s;}
static CB fromfl(int f){CB s=idc();int q=0;for(int i=10;i>=0;i--){s.eo[i]=f&1;q^=f&1;f>>=1;}s.eo[11]=q;return s;}
static CB fromsl(int k){CB s=idc();int a=8,b=0;for(int p=0;p<12;p++)if(C4[k]>>p&1)s.e[a++]=p;else s.e[b++]=p;return s;}
static u16 TT[45][2187],FT[45][2048],ST[45][495];const u64 NCO=2187ull*2048*495;
static void inittab(){for(int m=0;m<45;m++){for(int t=0;t<2187;t++)TT[m][t]=tw(mulc(fromtw(t),AX[m].m));for(int t=0;t<2048;t++)FT[m][t]=fl(mulc(fromfl(t),AX[m].m));for(int t=0;t<495;t++)ST[m][t]=sl(mulc(fromsl(t),AX[m].m));}}
static inline u64 co(int t,int f,int s){return((u64)s*2048+f)*2187+t;}
// the 16 symmetries that keep the U/D axis; s^-1 x s keeps cosets together
static vector<CB> SY;static u16 TS[16][2187],FS_[16][2048];
template<class T>static T*big(u64 n){void*p=mmap(0,n*sizeof(T),PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);if(p==MAP_FAILED){perror("mmap");exit(1);}madvise(p,n*sizeof(T),MADV_HUGEPAGE);return(T*)p;}
