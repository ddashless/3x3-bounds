// SQTM hub groups. The 16 cosets x*a (a = turns of one axis A) share the coordinate b in H; d(i,j) = SQTM cost of a_i^-1 a_j (0, 1 or 2).
// Goal: every b within 20 turns in EACH of the 16 cosets. Then every coset within 5 turns of a member is within 25.
#pragma once
#include "posq.h"
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
static u8*bA,*bB,*bC;
static void par0(u8*p){
  #pragma omp parallel for schedule(static)
  for(u64 k=0;k<NB;k+=1<<20)memset(p+k,0,min<u64>(1<<20,NB-k));}
static const int PCS=512;static string TMPD="./";
static void saveb(const u8*a,const string&fn){int fd=open(fn.c_str(),O_RDWR|O_CREAT|O_TRUNC,0644);if(fd<0){perror("save");exit(1);}
  #pragma omp parallel for schedule(dynamic,1)
  for(u64 k=0;k<NB;k+=1<<24){u64 n=min<u64>(1<<24,NB-k),d=0;while(d<n){ssize_t w=pwrite(fd,a+k+d,n-d,k+d);if(w<=0){perror("save");exit(1);}d+=w;}}
  if(close(fd)){perror("save");exit(1);}}
static void orfile(u8*a,const string&fn){int fd=open(fn.c_str(),O_RDONLY);if(fd<0){perror("orfile");exit(1);}
  #pragma omp parallel
  {const u64 S=1<<20;u8*q=(u8*)aligned_alloc(64,S);
   #pragma omp for schedule(dynamic,4)
   for(u64 k=0;k<NB;k+=S){u64 n=min<u64>(S,NB-k),d=0;while(d<n){ssize_t w=pread(fd,q+d,n-d,k+d);if(w<=0){perror("orfile");exit(1);}d+=w;}for(u64 i=0;i<n;i+=64)_mm512_storeu_si512(a+k+i,_mm512_or_si512(_mm512_loadu_si512(a+k+i),_mm512_loadu_si512(q+i)));}
   free(q);}
  close(fd);}
static inline u64 ex(){if(ORB.empty())initorbS();expandS(bA,bB,bC);return 0;} // bA = level n, bB = level n-1; bC = level n+1 before additions
static inline void rot3(){u8*t=bB;bB=bA;bA=bC;bC=t;} // after additions to bC
static int DD[16][16];static CB AE[16]; // clique metric, elements
static void initclique(int ax){AE[0]=idc();auto key=[&](int a,int b){return (a&3)*4+(b&3);};for(int i=0;i<16;i++){if(i)AE[i]=AX[ax*15+i-1].m;}
  // element i has a=i/4,b=i%4 (AX order)
  for(int i=0;i<16;i++)for(int j=0;j<16;j++){int k=key(j/4-i/4+4,j%4-i%4+4);DD[i][j]=k==0?0:costS(AX[ax*15+k-1]);}}
static int blockcode(int ax){for(int m=ax*15;m<ax*15+15;m++)if(costS(AX[m])==2){bool any=false;for(int j=0;j<NG;j++)if(AX[GX[j]].ax==ax&&(nxl[m]>>j&1))any=true;if(!any)return m;}abort();}
static string ff(int j){return TMPD+"f17_"+to_string(j)+".tmp";}
static const int SEG=256;struct Lst{vector<u32> v[SEG];u64 size()const{u64 n=0;for(auto&x:v)n+=x.size();return n;}}; // positions kept as offsets inside 256 pieces of the bitmap
static u64 sg(int p){return NB/64*p/SEG*64;}
static void zeros(const u8*a,Lst&L){
  #pragma omp parallel for schedule(dynamic,1)
  for(int p=0;p<SEG;p++){vector<u32> o;u64 lo=sg(p),hi=sg(p+1),z=0;for(u64 k=lo;k<hi;k+=8)z+=__builtin_popcountll(~*(const u64*)(a+k));o.reserve(z);for(u64 k=lo;k<hi;k+=8){u64 w=~*(const u64*)(a+k);while(w){o.push_back((k-lo)*8+__builtin_ctzll(w));w&=w-1;}}L.v[p].swap(o);}}
static u64 filt(Lst&L,const u8*a){
  #pragma omp parallel for schedule(dynamic,1)
  for(int p=0;p<SEG;p++){auto&v=L.v[p];const u8*b=a+sg(p);size_t k=0,n=v.size();for(size_t i=0;i<n;i++){if(i+24<n)_mm_prefetch((const char*)b+(v[i+24]>>3),_MM_HINT_T0);u32 x=v[i];if(!(b[x>>3]>>(x&7)&1))v[k++]=x;}v.resize(k);if(v.capacity()>2*k+1000)v.shrink_to_fit();}
  return L.size();}
static double T0_;static double el(){return omp_get_wtime()-T0_;}
struct Hub{Lst L[16];int st[16]={0};u64 left()const{u64 s=0;for(auto&l:L)s+=l.size();return s;}}; // st: 1 when the member has its own list
// Member j: list all words of up to W turns (W=16 or 17) whose first turn is not of axis A, extend by H, use what earlier members gave, filter their lists.
// bA after level n holds only elements h with a solution of h*x*a_j in at most n turns.
static int TGT=20;
static u64 turn(const CB&x,int j,int W,Hub&H){CB y=mulc(x,AE[j]);par0(bA);par0(bB);u64 w=0;for(int n=0;n<=15;n++)words(y,n,bA);
  for(int n=16;n<=TGT;n++){ex();if(n<=W)w=words(y,n,bC);
    if(n==17)saveb(bC,ff(j));
    if(n==18)for(int i=0;i<16;i++)if(H.st[i]&&DD[i][j]==1)orfile(bC,ff(i));
    if(n==19)for(int i=0;i<16;i++)if(H.st[i]&&DD[i][j]==2)orfile(bC,ff(i));
    rot3();if(n>=TGT-2)for(int i=0;i<16;i++)if(i!=j&&H.st[i]&&DD[i][j]==TGT-n)filt(H.L[i],bA);}
  if(H.st[j])filt(H.L[j],bA);else zeros(bA,H.L[j]);H.st[j]=1;return w;}
// Lean schedule: no reads of whole files. After a W=17 turn the levels TGT-1 and TGT-2 are saved, so later lists can be checked point by point.
static string fl(int j,int n){return TMPD+"lv"+to_string(n)+"_"+to_string(j)+".tmp";}
static u64 ptfilt(Lst&L,const string&fn){int fd=open(fn.c_str(),O_RDONLY);if(fd<0){perror("ptfilt");exit(1);}
  #pragma omp parallel for schedule(dynamic,1) num_threads(16)
  for(int p=0;p<SEG;p++){auto&v=L.v[p];size_t k=0;for(u32 x:v){u8 b;if(pread(fd,&b,1,sg(p)+(x>>3))!=1){perror("ptfilt");exit(1);}if(!(b>>(x&7)&1))v[k++]=x;}v.resize(k);}
  close(fd);return L.size();}
static int has17[16];
static u64 turn2(const CB&x,int j,int W,Hub&H,double*tw=nullptr){double T_[6]={},t_=omp_get_wtime();auto lap=[&](int i){double q=omp_get_wtime();T_[i]+=q-t_;t_=q;};CB y=mulc(x,AE[j]);par0(bA);par0(bB);u64 w=0;lap(0);for(int n=0;n<=15;n++)words(y,n,bA);lap(1);
  for(int n=16;n<=TGT;n++){ex();lap(2);if(n<=W){double t=omp_get_wtime();if(n==17)madvise(bB,NB,MADV_DONTNEED);/* level 15 is no longer needed */w=words(y,n,bC);for(int i=0;i<64;i++)if(bkmem[i])madvise(bkmem[i],(u64)NBK*BCAP*4,MADV_DONTNEED);if(tw)*tw=omp_get_wtime()-t;}lap(1);rot3();
    if(n>=TGT-2)for(int i=0;i<16;i++)if(i!=j&&H.st[i]&&DD[i][j]==TGT-n)filt(H.L[i],bA);
    if(W==17&&(n==TGT-1||n==TGT-2)){lap(4);saveb(bA,fl(j,n));lap(3);}lap(4);}
  if(H.st[j])filt(H.L[j],bA);else{
    for(int i=0;i<16;i++)if(i!=j&&has17[i]&&DD[i][j]==1)orfile(bA,fl(i,TGT-1));lap(5);
    zeros(bA,H.L[j]);H.st[j]=1;u64 z=H.L[j].size();double t=omp_get_wtime();
    for(int i=0;i<16;i++)if(i!=j&&has17[i]&&DD[i][j]==2)ptfilt(H.L[j],fl(i,TGT-2));
    printf("   %d: %lu after d1, %lu after d2, d2 %.1fs\n",j,z,H.L[j].size(),omp_get_wtime()-t);}
  lap(4);printf("   zero %.1f words %.1f expand %.1f save %.1f filter+list %.1f read %.1f\n",T_[0],T_[1],T_[2],T_[3],T_[4],T_[5]);if(W==17)has17[j]=1;return w;}
static vector<int> order(){vector<int> o{0};while(o.size()<16){double b=-1;int k=-1;for(int j=0;j<16;j++)if(!count(o.begin(),o.end(),j)){double s=0;for(int i:o)s+=DD[i][j]==1?1.7:0.47;if(s>b+1e-9)b=s,k=j;}o.push_back(k);}return o;}
// single positions: table of H within HT_ turns
static int HT_=10;static void inithtab(){par0(bA);par0(bB);u8 b[32];for(int j=0;j<32;j++)b[j]=j&15;u64 i0=leafidx(_mm256_loadu_si256((__m256i*)b));bA[i0>>3]|=1<<(i0&7);HTM_=(1<<25)-1;HTB.assign(HTM_+1,~0ull);u64 cnt=0;
  auto put=[&](u64 i,int d){u64 h=hh(i);while(HTB[h]!=~0ull)h=(h+1)&HTM_;HTB[h]=i<<4|d;cnt++;};put(i0,0);
  for(int d=1;d<=HT_;d++){ex();rot3();for(u64 k=0;k<NB/8;k++){u64 w=((u64*)bA)[k]&~((u64*)bB)[k];while(w){put(k*64+__builtin_ctzll(w),d);w&=w-1;}}fprintf(stderr,"H within %d: %lu\n",d,cnt);}if(cnt>(HTM_>>1))abort();}
static u64 finish(const CB&x,int ax,Hub&H,int rmax){u64 open=0;for(int j=0;j<16;j++){vector<u64> L;for(int p=0;p<SEG;p++)for(u32 q:H.L[j].v[p])L.push_back(sg(p)*8+q);
    for(int r=1;r<=rmax&&L.size();r++)for(int d=0;d<6&&L.size();d++){size_t was=L.size();double t=omp_get_wtime();pass(L,x,j?ax*15+j-1:45,d%3,d>=3,r,min(HT_,TGT-r));if(getenv("DBG")&&d%3==0)fprintf(stderr,"m%d r%d d%d %zu->%zu %.2fs\n",j,r,d,was,L.size(),omp_get_wtime()-t);}
    for(int p=0;p<SEG;p++)H.L[j].v[p].clear();for(u64 q:L){int p=0;while(q>=sg(p+1)*8)p++;H.L[j].v[p].push_back(q-sg(p)*8);}open+=L.size();}return open;}
