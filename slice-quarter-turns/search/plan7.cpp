// Greedy cover with SQTM cliques, radius R. usage: plan5 R N pool out ; scores by sampling uncovered classes via bitmap BFS on random subset
#include "cover.h"
static vector<int> G1;
static void ballv(const vector<array<int,3>>&S,int R,u8*mark,vector<u64>&all){ // plain BFS with a private mark array
  vector<array<int,3>> cur;auto put=[&](int t,int f,int s){u64 k=co(t,f,s);if(!(mark[k>>3]>>(k&7)&1)){mark[k>>3]|=1<<(k&7);all.push_back(k);cur.push_back({t,f,s});}};
  for(auto&q:S)put(q[0],q[1],q[2]);for(int l=0;l<R;l++){auto L=move(cur);cur.clear();for(auto&q:L)for(int m:G1)put(TT[m][q[0]],FT[m][q[1]],ST[m][q[2]]);}for(u64 k:all)mark[k>>3]=0;}
int main(int c,char**v){initcube();initc4();inittab();int R=atoi(v[1]),N=atoi(v[2]),P=atoi(v[3]);for(int m=0;m<45;m++)if(costS(AX[m])==1)G1.push_back(m);
  u8*cov=big<u8>(NCO/8+8);mt19937_64 r(atoi(v[5]));FILE*o=fopen(v[4],"w");u64 unc=NCO;double t0=omp_get_wtime();vector<u8*> mk(4);for(auto&p:mk)p=big<u8>(NCO/8+8);
  auto seeds=[&](u64 id,int ax,int im){CB x=rep(id);vector<array<int,3>> S;for(int a=0;a<16;a++){CB y=conj(a?mulc(x,AX[ax*15+a-1].m):x,im);S.push_back({tw(y),fl(y),sl(y)});}return S;};
  for(int n=0;n<N&&unc;n++){struct Cd{u64 id;int ax;u64 sc;};vector<Cd> C(n<3?4:P);for(auto&q:C){u64 k;do k=r()%NCO;while(cov[k>>3]>>(k&7)&1);int w=r()%R;CB x=rep(k);for(int i=0;i<w;i++)x=mulc(x,AX[G1[r()%G1.size()]].m);q={coord(x),(int)(r()%3),0};}
    #pragma omp parallel for schedule(dynamic,1) num_threads(4)
    for(size_t i=0;i<C.size();i++){vector<u64> A;ballv(seeds(C[i].id,C[i].ax,0),R,mk[omp_get_thread_num()],A);u64 s=0;for(u64 k:A)s+=!(cov[k>>3]>>(k&7)&1);C[i].sc=s;}
    auto&b=*max_element(C.begin(),C.end(),[](auto&a,auto&b){return a.sc<b.sc;});u64 add=0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(4) reduction(+:add)
    for(int im=0;im<16;im++){vector<u64> A;ballv(seeds(b.id,b.ax,im),R,mk[omp_get_thread_num()],A);for(u64 k:A){u8 z=__atomic_fetch_or(&cov[k>>3],1<<(k&7),__ATOMIC_RELAXED);add+=!(z>>(k&7)&1);}}
    unc-=add;if(unc<0.0355*NCO){FILE*z=fopen("cov7.bin","wb");fwrite(cov,1,NCO/8+8,z);fclose(z);n=N;}fprintf(o,"%lu %d\n",b.id,b.ax);if(n%20==19||n<3){printf("%d unc %lu %.6f add %lu %.0fs\n",n+1,unc,(double)unc/NCO,add,omp_get_wtime()-t0);fflush(stdout);fflush(o);}}}
