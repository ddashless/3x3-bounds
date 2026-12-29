// Fast check "position within T turns": phase-1 words of r turns into H, then a bitmap of H within T-r turns. BM[r] holds H within T-r.
#pragma once
#include "hub.h"
static u8*BM[32];static int RLO,RHI;
static void initbm(int T,int rlo,int rhi){RLO=rlo;RHI=rhi;bA=big<u8>(NB);bB=big<u8>(NB);bC=big<u8>(NB);u8 b[32];for(int j=0;j<32;j++)b[j]=j&15;par0(bA);par0(bB);u64 i0=leafidx(_mm256_loadu_si256((__m256i*)b));bA[i0>>3]|=1<<(i0&7);
  for(int d=1;d<=T-rlo;d++){ex();rot3();int r=T-d;if(r<=rhi&&r>=rlo+2){BM[r]=big<u8>(NB);
      #pragma omp parallel for
      for(u64 k=0;k<NB;k+=1<<20)memcpy(BM[r]+k,bA+k,min<u64>(1<<20,NB-k));}
  }
  BM[rlo]=bA;BM[rlo+1]=bB;munmap(bC,NB);}
struct Bt{static const int W=256;const u8*bm;vector<vector<PN>> buf;u8*ok;u64 lx[W];u32 li[W];int ln=0;u64 nl=0;Bt():buf(20,vector<PN>(W+64)){}
  void flush(){for(int i=0;i<ln;i++)if(bm[lx[i]>>3]>>(lx[i]&7)&1)ok[li[i]]=1;nl+=ln;ln=0;}
  inline void leaf(__m256i p,u32 id){u64 x=leafidx(p);_mm_prefetch((const char*)bm+(x>>3),_MM_HINT_T0);lx[ln]=x;li[ln++]=id;if(ln==W)flush();}
  void run(const PN*nd,int n,int r){u64 ei[W];int si[W];for(int i=0;i<n;i++){u32 xx=fsx[nd[i].fs];int s=xx&15;si[i]=s;ei[i]=(u64)(xx>>4)*2187+tws[s][nd[i].t];_mm_prefetch((char*)&ET[ei[i]],_MM_HINT_T0);}
    auto&o=buf[r];int k=0;for(int i=0;i<n;i++){if(ok[nd[i].id])continue;Entry&E=ET[ei[i]];unsigned __int128 v=E.w[0]|(unsigned __int128)E.w[1]<<32|(unsigned __int128)E.w[2]<<64;int d=(int)(v>>90);if(d>r)continue;const u64 M45=(1ull<<45)-1;u64 m=r==d?(u64)v&M45:r==d+1?(u64)(v>>45)&M45:M45;int s=si[i];m&=nxtc[s][nd[i].last];
      if(r==1){m&=~hc[s];while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;leaf(_mm256_shuffle_epi8(MP[j],nd[i].p),nd[i].id);}continue;}
      while(m){int j=minv[s][__builtin_ctzll(m)];m&=m-1;int g=GX[j];PN&q=o[k++];q.p=_mm256_shuffle_epi8(MP[j],nd[i].p);int f=nd[i].fs;q.fs=ST[g][f>>11]*2048+FT[g][f&2047];q.t=TT[g][nd[i].t];q.last=lastup[nd[i].last][j];q.id=nd[i].id;_mm_prefetch((char*)&fsx[q.fs],_MM_HINT_T0);if(k==W){run(o.data(),W,r-1);k=0;}}}
    if(k)run(o.data(),k,r-1);}
  // marks ok[i] for the positions solved within T turns; returns how many stay open
  int solve(const St*S,const St*Si,int n,u8*okk){ok=okk;vector<int> L(n);for(int i=0;i<n;i++)L[i]=i;vector<PN> o(W);for(int r=RLO;r<=RHI;r++)for(int d=0;d<6&&L.size();d++){bm=BM[r];
      for(size_t b=0;b<L.size();b+=W){int m=min<size_t>(W,L.size()-b);for(int i=0;i<m;i++){const St&s=d>=3?Si[L[b+i]]:S[L[b+i]];PN&q=o[i];u32 t;coordc(s,d%3,q.fs,t);q.t=t;q.p=conjp(s,d%3);q.id=L[b+i];q.last=45;_mm_prefetch((char*)&fsx[q.fs],_MM_HINT_T0);}run(o.data(),m,r);flush();}
      size_t k=0;for(int i:L)if(!ok[i])L[k++]=i;L.resize(k);}return L.size();}};
