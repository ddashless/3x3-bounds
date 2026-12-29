#pragma once
// Sticker model of the cube, taken from covercheck.cpp. Shares no code with the search programs.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <array>
#include <map>
#include <functional>
#include <set>
using namespace std;typedef uint64_t u64;typedef array<int,3> V;typedef pair<V,V> St;typedef array<int,48> P;
vector<St> L;map<St,int> ID;
vector<V> corner,edge;               // places, in the order the plan's numbering uses
vector<array<int,3>> cs;vector<array<int,2>> es; // sticker numbers of each place, reference sticker first
void need(bool b,const char*m){if(!b){printf("FAILED: %s\n",m);exit(1);}}
V turn(V v,int ax,int n){for(;n>0;n--){V w=v;int a=(ax+1)%3,b=(ax+2)%3;w[a]=v[b];w[b]=-v[a];v=w;}return v;}
P compose(const P&a,const P&b){P r;for(int i=0;i<48;i++)r[i]=b[a[i]];return r;} // first a, then b
P inverse(const P&a){P r;for(int i=0;i<48;i++)r[a[i]]=i;return r;}
P moving(function<St(St)> f){P r;for(int i=0;i<48;i++){auto it=ID.find(f(L[i]));need(it!=ID.end(),"sticker left the cube");r[i]=it->second;}return r;}
void setup(){for(int y=1;y>=-1;y-=2)for(int x=1;x>=-1;x-=2)for(int z=1;z>=-1;z-=2)corner.push_back({x,y,z});
  for(int y=1;y>=-1;y-=2){edge.push_back({1,y,0});edge.push_back({-1,y,0});edge.push_back({0,y,1});edge.push_back({0,y,-1});}
  for(int x=1;x>=-1;x-=2)for(int z=1;z>=-1;z-=2)edge.push_back({x,0,z});
  auto add=[&](V p,V d){ID[{p,d}]=L.size();L.push_back({p,d});return (int)L.size()-1;};
  for(V p:corner){V X={p[0],0,0},Y={0,p[1],0},Z={0,0,p[2]};bool s=p[0]*p[1]*p[2]>0;int a=add(p,Y),b=add(p,s?X:Z),c=add(p,s?Z:X);cs.push_back({a,b,c});}
  for(V p:edge){V X={p[0],0,0},Y={0,p[1],0},Z={0,0,p[2]};int a=add(p,p[1]?Y:Z),b=add(p,p[1]&&!p[0]?Z:X);es.push_back({a,b});}
  need(L.size()==48,"48 stickers");}
int mask4[495],num4[4096];
struct Co{int t,f,s;};
P build(Co k){P r;int c[8],sum=0;for(int i=6;i>=0;i--){c[i]=k.t%3;k.t/=3;sum+=c[i];}c[7]=(300-sum)%3;
  for(int i=0;i<8;i++)for(int m=0;m<3;m++)r[cs[i][m]]=cs[i][(m+c[i])%3];
  int e[12],q=0;for(int i=10;i>=0;i--){e[i]=k.f&1;k.f>>=1;q^=e[i];}e[11]=q;int mid=8,out=0;
  for(int i=0;i<12;i++){int pc=mask4[k.s]>>i&1?mid++:out++;for(int m=0;m<2;m++)r[es[pc][m]]=es[i][m^e[i]];}need(mid==12&&out==8,"edges");return r;}
Co read(const P&a){P at=inverse(a);auto place=[&](int st){return L[st].first;};Co k{0,0,0};int sum=0,q=0,m=0; // at[j] = sticker that sits at j
  for(int i=0;i<8;i++){int w=-1;for(int j=0;j<3;j++){int st=at[cs[i][j]];for(int c=0;c<8;c++)if(cs[c][0]==st)w=j;}need(w>=0,"corner");sum+=w;if(i<7)k.t=k.t*3+w;}need(sum%3==0,"twist sum");
  for(int i=0;i<12;i++){int w=-1;for(int j=0;j<2;j++){int st=at[es[i][j]];for(int c=0;c<12;c++)if(es[c][0]==st)w=j;}need(w>=0,"edge");q^=w;if(i<11)k.f=k.f*2+w;if(place(at[es[i][0]])[1]==0)m|=1<<i;}need(q==0,"flip sum");need(num4[m]>=0,"middle edges");k.s=num4[m];return k;}
const u64 N=2187ull*2048*495;
u64 idx(Co k){return((u64)k.s*2048+k.f)*2187+k.t;}
