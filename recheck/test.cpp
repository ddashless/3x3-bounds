#include <array>
#include "re.h"
// test 1: exact counts for short words (compare with stickers.py). test 2: every sweep bit against its definition. test 3: planted words. test 4: direct solver on set bits.
static u32 rs=1;static u32 rnd(){static u64 z=88172645463325252ull;z^=z<<13;z^=z>>7;z^=z<<17;return z>>20;}
static bool get(const u16*S,const Cube&c){int b;u64 w=hidx(ld(c.cp,8),ld(c.ep,12),b);return S[w]>>b&1;}
int main(int c,char**v){initAll();initNear();initDetours();
 auto word=[&](vector<array<int,3>> w){Cube X=ident();for(auto&t:w)X=mul(X,M[moveOf(t[0],t[1],t[2])]);return X;};
 vector<vector<array<int,3>>> xs={{},{{0,1,0}},{{0,1,0},{1,1,0}},{{2,1,2},{1,3,1},{0,1,0}}};
 for(size_t i=0;i<xs.size();i++)for(int L=0;L<=6;L++){clearBits(bitsA);u64 w=0;for(int l=0;l<=L;l++)w+=addLevel({word(xs[i])},-1,l,bitsA);printf("count X%zu L%d words %llu distinct %llu\n",i,L,(unsigned long long)w,(unsigned long long)countBits(bitsA));}
 fflush(stdout);
 Cube X=word({{0,3,0},{2,3,2},{1,1,3},{0,0,1},{1,2,1},{0,3,2},{2,1,2},{0,2,0}});vector<Cube>r;for(int k=16;k<32;k++)r.push_back(mul(X,M[k]));
 // planted words
 vector<pair<Cube,int>>pl;while(pl.size()<200000){Cube x=r[rnd()%16];int ax=1,n=0;for(int i=0;i<3;i++){int m;do m=rnd()%48;while(!(m&15)||m/16==ax);x=mul(x,M[m]);ax=m/16;n++;}
  while(int d=dist[cidx(coOf(x),slOf(x),eoOf(x))]){int m;Cube y;do{m=rnd()%48;if(!(m&15))continue;y=mul(x,M[m]);if(dist[cidx(coOf(y),slOf(y),eoOf(y))]==d-1)break;}while(1);x=y;n++;}
  if(n<=11)pl.push_back({x,n});}
 u16*S=bitsA,*T=bitsB;clearBits(S);
 for(int l=0;l<=11;l++){addLevel(r,1,l,S);u64 miss=0,chk=0;for(auto&p:pl)if(p.second<=l){chk++;miss+=!get(S,p.first);}printf("level %d planted %llu missing %llu\n",l,(unsigned long long)chk,(unsigned long long)miss);
  if(l==8){u64 b=0,g=0;vector<u64>q;for(u64 i=0;i<NW;i++)if(S[i])for(int j=0;j<12;j++)if(S[i]>>j&1)q.push_back(i*12+j);
   #pragma omp parallel for schedule(dynamic) reduction(+:g,b)
   for(size_t i=0;i<q.size();i++){int w;vector<int>p;if(reach(r,fromIdx(q[i]/12,q[i]%12),8,8,w,p))g++;else b++;}printf("level 8: all %llu set bits solved directly: good %llu bad %llu\n",(unsigned long long)q.size(),(unsigned long long)g,(unsigned long long)b);}}
 fflush(stdout);
 for(int l=12;l<=15;l++){u64 n=sweep(S,T);CHECK(n==countBits(T));u64 bad=0,set=0;
  #pragma omp parallel for reduction(+:bad,set)
  for(int t=0;t<4;t++){u64 z=1234567+t*999331+l;for(int i=0;i<1000000;i++){z^=z<<13;z^=z>>7;z^=z<<17;u64 w=(z>>8)%NW;int b=(z>>3)%12;Cube x=fromIdx(w,b);bool e=get(S,x);for(int k=0;k<48&&!e;k++)if((k&15)&&inHmove(k))e=get(S,mul(x,M[k]));bad+=e!=(bool)(T[w]>>b&1);set+=e;}}
  for(auto&p:pl){int m;do m=rnd()%48;while(!(m&15)||!inHmove(m));p.first=mul(p.first,M[m]);}
  u64 miss=0;for(auto&p:pl)miss+=!get(T,p.first);
  printf("sweep to %d: %llu set; 4000000 random entries compared with the definition, %llu set, wrong %llu; planted missing %llu\n",l,(unsigned long long)n,(unsigned long long)set,(unsigned long long)bad,(unsigned long long)miss);swap(S,T);}
 // detours: compare 20000 answers of the shortcut with the replayed direct solver, on positions of level 13 to 15
 clearBits(S);for(int l=0;l<=11;l++)addLevel(r,1,l,S);memcpy(bitsC,S,NW*2);{int yes=0,bad=0;
  #pragma omp parallel for schedule(dynamic,16) reduction(+:yes,bad)
  for(int t=0;t<20000;t++){u64 z=(t+1)*0x9E3779B97F4A7C15ull;z^=z>>29;z*=0xBF58476D1CE4E5B9ull;z^=z>>32;Cube w=fromIdx(z%NW,(z>>40)%12);if(detour(w)){yes++;int k;vector<int>p;if(!reach(r,w,15,10,k,p))bad++;}}
  printf("detour yes %d of 20000, not confirmed by the direct solver %d\n",yes,bad);}
 // replayable solutions for the sticker model
 FILE*f=fopen("sols.txt","w");for(int i=0;i<300;i++){Cube w=fromIdx((rnd()*(u64)rnd())%NW,rnd()%12);int k;vector<int>p;if(!reach(r,w,15,11,k,p)){printf("not solved\n");continue;}
  // w^-1 * X*m * p = identity, so w = X m p : print the word of w and an H check
  fprintf(f,"%d",16+k);for(int m:p)fprintf(f," %d",m);fprintf(f," |");for(int j=0;j<8;j++)fprintf(f," %d",w.cp[j]);for(int j=0;j<12;j++)fprintf(f," %d",w.ep[j]);fprintf(f,"\n");}
 fclose(f);}
