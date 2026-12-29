// Choose cosets so that every coset is within R turns of a chosen one (or of its 16 images).
#pragma once
#include "cube.h"
struct SymG{bool sw;int sx,sy,sz;V f(V v)const{V r=sw?V{v[2],v[1],v[0]}:v;return{r[0]*sx,r[1]*sy,r[2]*sz};}V inv(V v)const{V r{v[0]*sx,v[1]*sy,v[2]*sz};return sw?V{r[2],r[1],r[0]}:r;}};
static SymG symg(int i){return{(i&8)!=0,i&1?-1:1,i&2?-1:1,i&4?-1:1};}
static CB conj(const CB&x,int i){SymG s=symg(i);CB r;for(int p=0;p<8;p++){int q=find_(CP,s.f(CP[p]));V v0=s.inv(cfac(CP[q])[0]);int k=find_(cfac(CP[p]),v0);V to=cfac(CP[x.c[p]])[(k+x.co[p])%3];r.c[q]=find_(CP,s.f(CP[x.c[p]]));r.co[q]=find_(cfac(CP[r.c[q]]),s.f(to));}
  for(int p=0;p<12;p++){int q=find_(EP,s.f(EP[p]));V v0=s.inv(efac(EP[q])[0]);int k=find_(efac(EP[p]),v0);V to=efac(EP[x.e[p]])[k^x.eo[p]];r.e[q]=find_(EP,s.f(EP[x.e[p]]));r.eo[q]=find_(efac(EP[r.e[q]]),s.f(to));}return r;}
static u64 coord(const CB&x){return co(tw(x),fl(x),sl(x));}
static CB rep(u64 k){int t=k%2187;k/=2187;int f=k&2047,s=k>>11;CB a=fromsl(s),b=fromtw(t),c=fromfl(f);CB o=idc();o.co=b.co;o.eo=c.eo;CB r=mulc(a,o);
  int par=0;for(int i=0;i<12;i++)for(int j=i+1;j<12;j++)par^=r.e[j]<r.e[i];if(par){swap(r.c[0],r.c[1]);swap(r.co[0],r.co[1]);}if(coord(r)!=coord(mulc(a,o)))abort();return r;}
struct Cover{u8*d;int R;vector<vector<int>> bycost;u64 unc;
  Cover(int R_,int metric):R(R_){d=big<u8>(NCO);memset(d,99,NCO);vector<int> g;for(int m=0;m<45;m++)if(metric==2||costS(AX[m])==1)g.push_back(m);bycost={g};}
  u64 add(const vector<u64>&picks){ // bit 7 marks entries changed in this call
    for(u64 p:picks){CB x=rep(p);for(int i=0;i<16;i++)d[coord(conj(x,i))]=128;}
    auto&g=bycost[0];for(int l=0;l<R;l++){
      #pragma omp parallel for schedule(dynamic,64)
      for(int sf=0;sf<495*2048;sf++){int s=sf>>11,f=sf&2047;u8*row=d+(u64)sf*2187;for(int t=0;t<2187;t++)if(row[t]==(128|l))for(int m:g){u8&z=d[co(TT[m][t],FT[m][f],ST[m][s])];if((z&127)>l+1)z=128|(l+1);}}}
    u64 n=0;
    #pragma omp parallel for reduction(+:n)
    for(u64 i=0;i<NCO;i++){d[i]&=127;n+=d[i]>R;}return unc=n;}
  u64 uncovered(mt19937_64&r){while(1){u64 i=r()%NCO;for(int k=0;k<50000000;k++,i=i+1==NCO?0:i+1)if(d[i]>R)return i;}}
};
