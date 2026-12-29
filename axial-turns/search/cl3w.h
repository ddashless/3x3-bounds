// clq(x,ax,K): proves that for every b in H some member y of {x, x*(15 turns of axis ax)} has b within 15 ATM turns,
// so all 16 cosets lie within 16 turns. Returns the number of b left open (0 = proved).
#pragma once
#include "pos.h"
static u8*mA,*mB,*mU;
static void par0(u8*p){
  #pragma omp parallel for schedule(static)
  for(u64 k=0;k<NB;k+=1<<20)memset(p+k,0,min<u64>(1<<20,NB-k));}
static vector<u64> Hcount;
static void initclq(){RED=true;inith();initorb();initcomp(4);initpos();mA=big<u8>(NB);mB=big<u8>(NB);mU=big<u8>(NB);
  // table of all elements of H within 7 turns: key = index*8 + distance
  par0(mA);u8 b[32];for(int j=0;j<32;j++)b[j]=j&15;u64 i0=leafidx(_mm256_loadu_si256((__m256i*)b));mA[i0>>3]|=1<<(i0&7);HTM_=(1<<25)-1;HTB.assign(HTM_+1,~0ull);
  auto put=[&](u64 i,int d){u64 h=hh(i);while(HTB[h]!=~0ull){if(HTB[h]>>3==i)return;h=(h+1)&HTM_;}HTB[h]=i<<3|d;};put(i0,0);
  for(int d=1;d<=7;d++){Hcount.push_back(expandA(mA,mB));swap(mA,mB);
    #pragma omp parallel for schedule(static)
    for(u64 k=0;k<NB/8;k++){u64 w=((u64*)mA)[k]&~((u64*)mB)[k];while(w){
      #pragma omp critical
      put(k*64+__builtin_ctzll(w),d);
      w&=w-1;}}}}
static void phase(const vector<CB>&Y,int n0,int n1,u8*Z,u8*X){BX=X;par0(Z);par0(X);for(auto&y:Y)for(int n=n0;n<=n1;n++)words(y,n,Z);}
static u64 clq(const CB&x,int ax,int K,string&log,u64 lim=~0ull,int W=12){if((ET[(u64)fsc[sl(x)*2048+fl(x)]*2187+tws[fss[sl(x)*2048+fl(x)]][tw(x)]].w[2]>>26)<1)abort();
  double t0=omp_get_wtime();auto T=[&]{return omp_get_wtime()-t0;};char b[300];
  vector<pair<int,int>> v;for(int i=0;i<15;i++){CB y=mulc(x,AX[ax*15+i].m);int s=fss[sl(y)*2048+fl(y)];Entry&E=ET[(u64)fsc[sl(y)*2048+fl(y)]*2187+tws[s][tw(y)]];v.push_back({(int)(E.w[2]>>26),i});}stable_sort(v.begin(),v.end());
  vector<CB> Y{x};for(int i=0;i<K;i++)Y.push_back(mulc(x,AX[ax*15+v[i].second].m));
  phase(Y,4,W-1,mB,mU);merge4(mB,mU,mA,true);double t1=T();expandA(mA,mU);phase(Y,W,W,mB,mA);double t2=T();merge4(mB,mA,mU,false);u64 left=0;for(int n=W+1;n<=15;n++){left=NB*8-expandA(mU,mB);swap(mU,mB);}swap(mU,mB);double t3=T();
  snprintf(b,300,"left %lu [%.1f %.1f %.1f]",left,t1,t2,t3);log+=b;if(!left)return 0;if(left>lim)return left;auto L=listzero(mB);
  for(int r=7;r<=11&&L.size();r++)for(int k=0;k<16&&L.size();k++)for(int d=0;d<5&&L.size();d++){size_t was=L.size();double q=T();pass(L,x,k?ax*15+v[(k+K-1)%15].second:45,d<2?d+1:d-2,d>=2,r,min(7,15-r));if(getenv("DBG")&&(k<2||k==9))fprintf(stderr,"  r%d k%d d%d %zu->%zu %.2f\n",r,k,d,was,L.size(),T()-q);}
  snprintf(b,300," -> %zu %.1fs",L.size(),T());log+=b;return L.size();}
