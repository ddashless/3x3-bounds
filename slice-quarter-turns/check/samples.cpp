// Draws test positions with the sticker model. usage: samples plan.txt nA nB seed outA outB
// A: random members of planned blocks (claim: within 21 turns, unless listed as left over). B: random positions all of whose six views lie in open blocks (claim: within 25).
// One line per position: 48 numbers, the place of each sticker.
#include "stick.h"
#include <random>
#include <omp.h>
int main(int argc,char**argv){setvbuf(stdout,0,_IOLBF,0);need(argc>6,"usage");setup();int nA=atoi(argv[2]),nB=atoi(argv[3]);u64 seed=atoll(argv[4]);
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

  printf("open %lu\n",N-tot);need(N-tot==78625656,"open count");
  mt19937_64 r(seed);auto line=[&](FILE*o,const P&p){for(int i=0;i<48;i++)fprintf(o,"%d ",p[i]);fputc('\n',o);};
  vector<pair<u64,int>> pl;f=fopen(argv[1],"r");while(fscanf(f,"%lu %d",&x,&ax)==2)pl.push_back({x,ax});
  vector<P> hg={axis(1,1,0),axis(1,0,1),axis(0,2,0),axis(0,0,2),axis(2,2,0),axis(2,0,2)};
  auto odd=[&](const P&p){int q=0,c[8],e[12];for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int m=0;m<3;m++)if(p[cs[i][0]]==cs[j][m])c[i]=j;for(int i=0;i<12;i++)for(int j=0;j<12;j++)for(int m=0;m<2;m++)if(p[es[i][0]]==es[j][m])e[i]=j;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)q^=c[j]<c[i];for(int i=0;i<12;i++)for(int j=i+1;j<12;j++)q^=e[j]<e[i];return q;};
  P sw;for(int i=0;i<48;i++)sw[i]=i;for(int m=0;m<2;m++)swap(sw[es[0][m]],sw[es[1][m]]);for(auto&g:one)need(!odd(g),"turns keep the parity rule");
  FILE*o=fopen(argv[5],"w");for(int i=0;i<nA;i++){auto g=pl[r()%pl.size()];u64 k=g.first;P y=compose(build({(int)(k%2187),(int)(k/2187%2048),(int)(k/2187/2048)}),axis(g.second,r()%4,r()%4));P h=hg[0];for(int j=0;j<120;j++)h=compose(h,hg[r()%6]);P p=compose(h,y);
    // build() ignores the parity rule, so half of these are not reachable by turns; swapping two pieces inside the block repairs that
    if(odd(p))p=compose(sw,p);need(!odd(p)&&idx(read(p))==idx(read(y)),"same block");line(o,p);}fclose(o);
  // turning the whole cube about the diagonal gives the other two axes
  P d=moving([](St s){auto g=[](V v){return V{v[1],v[2],v[0]};};return St{g(s.first),g(s.second)};}),di=inverse(d);
  vector<P> hit;u64 tries=0;double t0=omp_get_wtime();
  #pragma omp parallel reduction(+:tries)
  {mt19937_64 q(seed*1000+omp_get_thread_num());auto open=[&](const P&p){u64 z=idx(read(p));return !(seen[z>>6]>>(z&63)&1);};
   int c[8],e[12],co[8],eo[12];for(int i=0;i<8;i++)c[i]=i;for(int i=0;i<12;i++)e[i]=i;
   while(1){bool stop;
     #pragma omp critical
     stop=(int)hit.size()>=nB;
     if(stop)break;
     for(int rep=0;rep<2000000;rep++){tries++;u64 w=q();for(int i=7;i>0;i--){swap(c[i],c[w%(i+1)]);w/=i+1;}w=q();for(int i=11;i>0;i--){swap(e[i],e[w%(i+1)]);w/=i+1;}w=q();int s=0;for(int i=0;i<7;i++){co[i]=w%3;w/=3;s+=co[i];}co[7]=(21-s)%3;s=0;for(int i=0;i<11;i++){eo[i]=w&1;w>>=1;s^=eo[i];}eo[11]=s;
       // block of the first view straight from the pieces
       int at[8],ae[12],m=0;for(int i=0;i<8;i++)at[c[i]]=co[i];for(int i=0;i<12;i++)ae[e[i]]=eo[i];Co k{0,0,0};for(int i=0;i<7;i++)k.t=k.t*3+at[i];for(int i=0;i<11;i++)k.f=k.f*2+ae[i];for(int i=8;i<12;i++)m|=1<<e[i];k.s=num4[m];u64 z=idx(k);if(seen[z>>6]>>(z&63)&1)continue;
       int pr=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)pr^=c[j]<c[i];for(int i=0;i<12;i++)for(int j=i+1;j<12;j++)pr^=e[j]<e[i];if(pr)continue;
       P p;for(int i=0;i<8;i++)for(int j=0;j<3;j++)p[cs[i][j]]=cs[c[i]][(j+co[i])%3];for(int i=0;i<12;i++)for(int j=0;j<2;j++)p[es[i][j]]=es[e[i]][j^eo[i]];
       need(open(p),"first view");P y=inverse(p);if(!open(y))continue;bool ok=true;for(int a=1;a<3&&ok;a++){p=compose(compose(di,p),d);y=compose(compose(di,y),d);ok=open(p)&&open(y);}if(!ok)continue;
       #pragma omp critical
       {hit.push_back(p);printf("hit %zu %.0fs\n",hit.size(),omp_get_wtime()-t0);}}}}
  printf("tries %lu hits %zu\n",tries,hit.size());o=fopen(argv[6],"w");for(auto&p:hit)line(o,p);fclose(o);}
