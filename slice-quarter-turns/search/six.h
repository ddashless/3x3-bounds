// Six-view join.
#pragma once
// For a fixed corner state, list the edge states whose position is open in all three forward and all three inverse views.
#include "join.h"
#include "solv.h"
#include "par.h"
struct Ed{u64 key;u32 arr;u32 f;}; // edge class: 3x3x2 counts of (piece type, position type, flip)
static u8 PT[12];
static u64 keyf(const u8*ty,u32 f){u64 k=0;int q=0;for(int p=0;p<12;p++){int b=p<11?f>>(10-p)&1:q;q^=b;k+=1ull<<(3*(ty[p]*6+PT[p]*2+b));}return k;}
static u64 keyi(const u8*ty,u32 f){u64 k=0;int q=0;for(int e=0;e<12;e++){int b=e<11?f>>(10-e)&1:q;q^=b;k+=1ull<<(3*(PT[e]*6+ty[e]*2+b));}return k;} // same table read from the inverse
static int clsidx(const u8*c,const u8*co){static int rk[256];static bool in=[]{int n=0;for(int m=0;m<256;m++)rk[m]=__builtin_popcount(m)==4?n++:-1;return true;}();int m=0,o[8];for(int e=0;e<8;e++){if(CP[e][0]*CP[e][1]*CP[e][2]>0)m|=1<<c[e];o[c[e]]=co[e];}int t=0;for(int i=0;i<7;i++)t=t*3+o[i];return rk[m]*2187+t;}
static void edgelist(const Ccl&k,vector<Ed>&L,bool inv){L.clear();for(size_t ai=0;ai<ARR.size();ai++){auto&a=ARR[ai];const u64*A=VB[0][k.t[0]][a.s[0]],*B=VB[1][k.t[1]][a.s[1]],*C=VB[2][k.t[2]][a.s[2]];const XT&x0=XTB[a.x[0]],&x1=XTB[a.x[1]],&x2=XTB[a.x[2]];
    for(int q=0;q<4;q++){alignas(64) u64 w[8];_mm512_store_si512(w,_mm512_and_si512(_mm512_and_si512(xl(A,q,x0),xl(B,q,x1)),xl(C,q,x2)));for(int i=0;i<8;i++)while(w[i]){u32 f=q*512+i*64+__builtin_ctzll(w[i]);w[i]&=w[i]-1;L.push_back({inv?keyi(a.ty,f):keyf(a.ty,f),(u32)ai,f});}}}
  sort(L.begin(),L.end(),[](const Ed&a,const Ed&b){return a.key<b.key;});}
// all edge states with forward class A and inverse class B: pieces e -> position, cell by cell
template<class F>static void perms(const Ed&A,const Ed&B,F emit){const u8*ty=ARR[A.arr].ty,*tz=ARR[B.arr].ty;int np[18]={},ne[18]={};u8 P[18][4],E[18][4];int q=0;for(int p=0;p<12;p++){int b=p<11?A.f>>(10-p)&1:q;q^=b;int k=ty[p]*6+PT[p]*2+b;P[k][np[k]++]=p;}q=0;u8 eo[12];for(int e=0;e<12;e++){int b=e<11?B.f>>(10-e)&1:q;q^=b;eo[e]=b;int k=PT[e]*6+tz[e]*2+b;E[k][ne[k]++]=e;}
  int cs[18],nc=0;for(int k=0;k<18;k++)if(np[k])cs[nc++]=k;u8 at[12];auto rec=[&](auto&&self,int i)->void{if(i==nc){emit(at,eo);return;}int k=cs[i],n=np[k];u8 z[4]={0,1,2,3};do{for(int j=0;j<n;j++)at[E[k][j]]=P[k][z[j]];self(self,i+1);}while(next_permutation(z,z+n));};rec(rec,0);}
