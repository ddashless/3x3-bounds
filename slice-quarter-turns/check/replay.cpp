// Replays turn words with the sticker model. usage: replay limit words.txt    line: 48 places, then the number of turns, then for each turn axis a b
// a quarters of the + face layer and b quarters of the - face layer, both about the + axis; only (1,0) (3,0) (0,1) (0,3) (1,1) (3,3) count as one turn.
#include "stick.h"
int main(int c,char**v){setup();int lim=atoi(v[1]);FILE*f=fopen(v[2],"r");need(c>2&&f,"usage");long n=0,bad=0;int mx=0;int x;map<int,int> H;
  auto axis=[&](int ax,int a,int b){return moving([&](St s){int n=s.first[ax]==1?a:s.first[ax]==-1?b:0;return St{turn(s.first,ax,n),turn(s.second,ax,n)};});};
  map<array<int,3>,P> M;for(int ax=0;ax<3;ax++)for(auto ab:vector<pair<int,int>>{{1,0},{3,0},{0,1},{0,3},{1,1},{3,3}})M[{ax,ab.first,ab.second}]=axis(ax,ab.first,ab.second);
  while(fscanf(f,"%d",&x)==1){P p;p[0]=x;for(int i=1;i<48;i++)need(fscanf(f,"%d",&p[i])==1,"line");int k;need(fscanf(f,"%d",&k)==1,"count");for(int i=0;i<k;i++){array<int,3> m;need(fscanf(f,"%d %d %d",&m[0],&m[1],&m[2])==3,"turn");auto it=M.find(m);need(it!=M.end(),"not a single turn");p=compose(p,it->second);}
    bool ok=k<=lim;for(int i=0;i<48;i++)ok&=p[i]==i;n++;bad+=!ok;H[k]++;}
  need(feof(f),"end");printf("words %ld, wrong %ld, limit %d\n",n,bad,lim);for(auto&h:H)printf("%d turns: %d\n",h.first,h.second);}
