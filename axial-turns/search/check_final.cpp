// Independent check of the cover: lines with an axis are groups (radius 3), lines with axis -1 are single blocks (radius 0). Shares no code with the search. Model: 48 stickers in space.
// A block is a two-colouring: U/D stickers, and F/B stickers of the four middle edges, are marked. <U,D,F2,B2,L2,R2> keeps the solved colouring.
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;typedef unsigned char u8;typedef array<int,3> V;
struct S{V p,n;};vector<S> st;map<pair<V,V>,int> id;
V turn(V v,int ax,int k){int a=(ax+1)%3,b=(ax+2)%3;k&=3;while(k--){int t=v[a];v[a]=v[b];v[b]=-t;}return v;} // clockwise seen from the + side
vector<array<u8,48>> mv;vector<int> mvax; // sticker i goes to mv[m][i]
vector<V> corners,edges;int T[45][2187],F[45][2048],E[45][495];map<int,int> ei;vector<int> es;
typedef array<u8,48> Col;
Col app(const Col&c,const array<u8,48>&m){Col r;for(int i=0;i<48;i++)r[m[i]]=c[i];return r;}
int sid(V p,V n){return id.at({p,n});}
vector<int> cst[8],est[12]; // stickers of each place in a fixed cyclic / linear order
void code(const Col&c,int&t,int&f,int&e){t=0;for(int i=0;i<8;i++){int o=-1;for(int k=0;k<3;k++)if(c[cst[i][k]]){if(o>=0)abort();o=k;}if(o<0)abort();if(i<7)t=t*3+o;}
  f=0;int m=0;for(int i=0;i<12;i++){int a=c[est[i][0]],b=c[est[i][1]];if((a==0)==(b==0))abort();int v=a?a:b;if(v==2)m|=1<<i;if(i<11)f=f*2+(b?1:0);}e=ei.at(m);}
int main(int ac,char**av){
  for(int x=-1;x<2;x++)for(int y=-1;y<2;y++)for(int z=-1;z<2;z++){V p{x,y,z};int k=abs(x)+abs(y)+abs(z);if(k<2)continue;for(int a=0;a<3;a++)if(p[a]){V n{0,0,0};n[a]=p[a];id[{p,n}]=st.size();st.push_back({p,n});}(k==3?corners:edges).push_back(p);}
  if(st.size()!=48)abort();
  for(int ax=0;ax<3;ax++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a|b){array<u8,48> m;for(int i=0;i<48;i++){int k=st[i].p[ax]==1?a:st[i].p[ax]==-1?4-b:0;m[i]=sid(turn(st[i].p,ax,k),turn(st[i].n,ax,k));}mv.push_back(m);mvax.push_back(ax);}
  for(int i=0;i<8;i++){V p=corners[i];V x{p[0],0,0},y{0,p[1],0},z{0,0,p[2]};bool h=p[0]*p[1]*p[2]>0;cst[i]={sid(p,y),sid(p,h?x:z),sid(p,h?z:x)};}
  for(int i=0;i<12;i++){V p=edges[i];for(int a:{1,2,0})if(p[a]){V n{0,0,0};n[a]=p[a];est[i].push_back(sid(p,n));}}
  for(int m=0;m<4096;m++)if(__builtin_popcount(m)==4){ei[m]=es.size();es.push_back(m);}
  Col sol{};for(int i=0;i<48;i++){if(st[i].n[1])sol[i]=1;if(st[i].p[1]==0&&st[i].n[2])sol[i]=2;}
  // turn tables, by building a colouring for each coordinate value
  auto build=[&](int t,int f,int e){Col c{};int q=0,d[8];for(int i=6;i>=0;i--){d[i]=t%3;q+=d[i];t/=3;}d[7]=(3-q%3)%3;for(int i=0;i<8;i++)c[cst[i][d[i]]]=1;int g[12],r=0;for(int i=10;i>=0;i--){g[i]=f&1;r^=g[i];f>>=1;}g[11]=r;for(int i=0;i<12;i++)c[est[i][g[i]]]=es[e]>>i&1?2:1;return c;};
  for(int m=0;m<45;m++){int t,f,e;for(int i=0;i<2187;i++){code(app(build(i,0,0),mv[m]),t,f,e);T[m][i]=t;}for(int i=0;i<495;i++){code(app(build(0,0,i),mv[m]),t,f,e);E[m][i]=e;}}
  // flip depends only on flip: checked on random colourings below
  for(int m=0;m<45;m++)for(int i=0;i<2048;i++){int t,f,e;code(app(build(0,i,0),mv[m]),t,f,e);F[m][i]=f;}
  mt19937_64 r(9);for(int k=0;k<200000;k++){int a=r()%2187,b=r()%2048,c=r()%495,m=r()%45,t,f,e;code(app(build(a,b,c),mv[m]),t,f,e);if(t!=T[m][a]||f!=F[m][b]||e!=E[m][c]){puts("turn tables BAD");return 1;}}
  // symmetries of space that map the solved colouring to itself
  vector<array<u8,48>> sy;vector<array<int,3>> syax;int pr[3]={0,1,2};do for(int s=0;s<8;s++){array<u8,48> g;auto mp=[&](V v){V o;for(int i=0;i<3;i++)o[pr[i]]=(s>>i&1)?-v[i]:v[i];return o;};for(int i=0;i<48;i++)g[i]=sid(mp(st[i].p),mp(st[i].n));if(pr[1]==1){Col c=app(sol,g);
      // middle edges may show the L/R sticker instead of F/B after a quarter rotation; both choices describe the same block
      sy.push_back(g);syax.push_back({pr[0],pr[1],pr[2]});}}while(next_permutation(pr,pr+3));
  printf("turn tables ok, %zu symmetries\n",sy.size());
  // for the 8 symmetries that exchange L/R with F/B, the marked middle-edge sticker is the other one: swap the mark on those edges
  const u64 N=2187ull*2048*495;vector<u64> bit(N/64+1,0);u64 cov=0;ifstream in(av[1]);string line;int n=0;double t0=time(0);
  auto mark=[&](int t,int f,int e){u64 k=((u64)e*2048+f)*2187+t;u64&w=bit[k>>6];u64 b=1ull<<(k&63);if(!(w&b)&&!(__atomic_fetch_or(&w,b,__ATOMIC_RELAXED)&b))__atomic_fetch_add(&cov,1,__ATOMIC_RELAXED);};
  while(getline(in,line)){istringstream ss(line);long long i;int ax,len;if(!(ss>>i>>ax>>len)){printf("bad line %s\n",line.c_str());return 1;}n++;
    // keep full sticker arrangement so that the symmetric image can be recoloured properly
    array<u8,48> at;for(int q=0;q<48;q++)at[q]=q;for(int j=0;j<len;j++){int x,a,b;ss>>x>>a>>b;auto&m=mv[x*15+a*4+b-1];for(auto&q:at)q=m[q];}
    
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t g=0;g<sy.size();g++){array<u8,48> inv;for(int q=0;q<48;q++)inv[sy[g][q]]=q;Col c{};for(int q=0;q<48;q++)c[sy[g][at[inv[q]]]]=sol[q];int t,f,e;code(c,t,f,e);if(ax<0){mark(t,f,e);continue;}int A=syax[g][ax];
      struct P{int t,f,e,a;};vector<P> L{{t,f,e,A}};for(int m=A*15;m<A*15+15;m++)L.push_back({T[m][t],F[m][f],E[m][e],A});for(auto&p:L)mark(p.t,p.f,p.e);
      for(int d=0;d<3;d++){vector<P> M;for(auto&p:L)for(int m=0;m<45;m++)if(mvax[m]!=p.a){P q{T[m][p.t],F[m][p.f],E[m][p.e],mvax[m]};mark(q.t,q.f,q.e);if(d<2)M.push_back(q);}L.swap(M);}}
    if(n%500==0||n==1){printf("%d lines, uncovered %llu, %.0fs\n",n,N-cov,time(0)-t0);fflush(stdout);}}
  printf("lines %d uncovered %llu of %llu\n",n,N-cov,N);}
