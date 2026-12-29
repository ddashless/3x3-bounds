// Separate check of the cover used for 3x3x3 SQTM 25. Shares no code with the search programs.
// Cube = 48 stickers, each a (cubie place, outward direction) pair. A state is a map sticker -> place of the sticker.
// usage: covercheck plan.txt      prints the number of blocks of <U,D,F2,B2,L2,R2> farther than 4 turns from every planned block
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
int main(int argc,char**argv){setvbuf(stdout,0,_IOLBF,0);need(argc>1,"usage");setup();
  {int n=0;for(int m=0;m<4096;m++){num4[m]=-1;if(__builtin_popcount(m)==4){mask4[n]=m;num4[m]=n++;}}need(n==495,"495");}
  // axis turns: a quarters of the + face layer and b quarters of the - face layer, both about the + axis
  auto axis=[&](int ax,int a,int b){return moving([&](St s){int n=s.first[ax]==1?a:s.first[ax]==-1?b:0;return St{turn(s.first,ax,n),turn(s.second,ax,n)};});};
  vector<P> one;for(int ax=0;ax<3;ax++)for(auto ab:vector<pair<int,int>>{{1,0},{3,0},{0,1},{0,3},{1,1},{3,3}})one.push_back(axis(ax,ab.first,ab.second)); // {1,1}: slice turn seen with fixed centres
  need(set<P>(one.begin(),one.end()).size()==18,"18 turns");
  vector<P> sym;for(int a=-1;a<=1;a+=2)for(int b=-1;b<=1;b+=2)for(int c=-1;c<=1;c+=2)for(int sw=0;sw<2;sw++){auto g=[=](V v){V w={a*v[0],b*v[1],c*v[2]};if(sw)swap(w[0],w[2]);return w;};sym.push_back(moving([&](St s){return St{g(s.first),g(s.second)};}));}
  static int T[18][2187],F[18][2048],S[18][495];
  for(int m=0;m<18;m++){for(int t=0;t<2187;t++)T[m][t]=read(compose(build({t,0,0}),one[m])).t;for(int f=0;f<2048;f++)F[m][f]=read(compose(build({0,f,0}),one[m])).f;for(int s=0;s<495;s++)S[m][s]=read(compose(build({0,0,s}),one[m])).s;}
  srand(1);for(int i=0;i<20000;i++){Co k{rand()%2187,rand()%2048,rand()%495};P p=build(k);Co z=read(p);need(idx(z)==idx(k),"round trip");int m=rand()%18;Co y=read(compose(p,one[m]));need(y.t==T[m][k.t]&&y.f==F[m][k.f]&&y.s==S[m][k.s],"turn tables");}
  u64 W=N/64+1;vector<u64> seen(W),cur(W),nxt(W);FILE*f=fopen(argv[1],"r");need(f,"plan");u64 x;int ax;long groups=0;u64 seeds=0;
  while(fscanf(f,"%lu %d",&x,&ax)==2){need(x<N&&ax>=0&&ax<3,"plan entry");groups++;Co k{(int)(x%2187),(int)(x/2187%2048),(int)(x/2187/2048)};P p=build(k);
    for(int a=0;a<4;a++)for(int b=0;b<4;b++){P y=compose(p,axis(ax,a,b));for(auto&s:sym){u64 z=idx(read(compose(compose(inverse(s),y),s)));if(!(seen[z>>6]>>(z&63)&1)){seen[z>>6]|=1ull<<(z&63);seeds++;}}}}
  need(feof(f),"plan read to the end");cur=seen;printf("groups %ld, planned blocks with images %lu\n",groups,seeds);u64 tot=seeds;
  for(int d=1;d<=4;d++){
    #pragma omp parallel for schedule(dynamic,256)
    for(u64 w=0;w<W;w++){u64 v=cur[w];while(v){u64 z=w*64+__builtin_ctzll(v);v&=v-1;int t=z%2187,ff=z/2187%2048,s=z/2187/2048;for(int m=0;m<18;m++){u64 y=((u64)S[m][s]*2048+F[m][ff])*2187+T[m][t];u64 b=1ull<<(y&63);if(!(__atomic_load_n(&seen[y>>6],__ATOMIC_RELAXED)&b)&&!(__atomic_load_n(&nxt[y>>6],__ATOMIC_RELAXED)&b))__atomic_fetch_or(&nxt[y>>6],b,__ATOMIC_RELAXED);}}}
    u64 n=0;for(u64 w=0;w<W;w++){n+=__builtin_popcountll(nxt[w]);seen[w]|=nxt[w];cur[w]=nxt[w];nxt[w]=0;}tot+=n;printf("distance %d: %lu blocks\n",d,n);}
  printf("covered %lu of %lu, open %lu\n",tot,N,N-tot);}
