// Greedy list of cliques (coset x, axis) so that every coset is within 3 turns of a member of a chosen clique or of one of its 16 images.
#include "cover.h"
static u64*cov;struct C3{u8 v;};static vector<array<int,3>> Wd; // canonical words of up to 3 turns
struct Ev{vector<u64> h;vector<u32> ep;u32 e=0;Ev():h(1<<21),ep(1<<21,0){}bool ins(u64 k){u64 i=(k*0x9E3779B97F4A7C15ull)>>43;while(ep[i]==e){if(h[i]==k)return false;i=(i+1)&((1<<21)-1);}ep[i]=e;h[i]=k;return true;}};
template<class F>static void ball(int t,int f,int s,int ax,F fn){ // all cosets within 3 turns of the 16 members
  struct N{int t,f,s,a;};vector<N> L{{t,f,s,-1}};for(int m=ax*15;m<ax*15+15;m++)L.push_back({TT[m][t],FT[m][f],ST[m][s],-1});for(auto&n:L){n.a=ax;fn(co(n.t,n.f,n.s));}
  for(int d=0;d<3;d++){vector<N> M;M.reserve(L.size()*(d<2?30:0));for(auto&n:L)for(int m=0;m<45;m++)if(m/15!=n.a){N q{TT[m][n.t],FT[m][n.f],ST[m][n.s],m/15};fn(co(q.t,q.f,q.s));if(d<2)M.push_back(q);}L.swap(M);}}

typedef array<int,4> Cd;
static u64 score(Ev&E,const Cd&k){E.e++;u64 q=0;ball(k[0],k[1],k[2],k[3],[&](u64 i){if(!(cov[i>>6]>>(i&63)&1))q+=E.ins(i);});return q;}
int main(int c,char**v){initcube();initc4();inittab();int PN=atoi(v[1]),PK=atoi(v[2]);double lim=atof(v[3]);cov=big<u64>(NCO/64+1);for(u64 i=NCO;i<(NCO/64+1)*64;i++)cov[i>>6]|=1ull<<(i&63);
  mt19937_64 r(78);double t0=omp_get_wtime();FILE*o=fopen("plan2.txt","w");u64 unc=NCO;vector<Ev> ev(4);int n=0;vector<pair<u64,Cd>> pool;
  while(unc&&omp_get_wtime()-t0<lim){ // pool of candidates near uncovered cosets, then lazy greedy (old scores are upper bounds)
    stable_sort(pool.begin(),pool.end(),[](auto&a,auto&b){return a.first>b.first;});if((int)pool.size()>PN/2)pool.resize(PN/2);
    vector<u64> us;if(unc<200000000){u64 step=max<u64>(1,unc/PN);u64 k=r()%step;for(u64 w=0;w<=NCO/64;w++){u64 z=~cov[w];while(z){if(k--==0){us.push_back(w*64+__builtin_ctzll(z));k=step-1;}z&=z-1;}}}else while((int)us.size()<PN){u64 u=r()%NCO;if(!(cov[u>>6]>>(u&63)&1))us.push_back(u);}
    while((int)us.size()<PN&&us.size())us.push_back(us[r()%us.size()]);
    size_t old=pool.size();for(int k=0;k<PN;k++){u64 u=us[k%us.size()];int t=u%2187,f=u/2187%2048,s=u/2187/2048;int st=r()%4;for(int i=0;i<st;i++){int m=r()%45;t=TT[m][t];f=FT[m][f];s=ST[m][s];}pool.push_back({0,Cd{t,f,s,(int)(r()%3)}});}
    #pragma omp parallel for schedule(dynamic,8) num_threads(4)
    for(size_t k=0;k<pool.size();k++)pool[k].first=score(ev[omp_get_thread_num()],pool[k].second);(void)old;
    priority_queue<pair<u64,int>> Q;for(size_t k=0;k<pool.size();k++)Q.push({pool[k].first,(int)k});
    double ev0=0;for(int g=0;g<PK&&unc&&Q.size();g++){int best=-1;u64 bs=0;
      int tried=0;while(Q.size()&&Q.top().first>bs&&tried<32){int ids[8],m=0;while(m<8&&Q.size()&&Q.top().first>bs){ids[m++]=Q.top().second;Q.pop();}
        #pragma omp parallel for schedule(dynamic,1) num_threads(4)
        for(int j=0;j<m;j++)pool[ids[j]].first=score(ev[omp_get_thread_num()],pool[ids[j]].second);
        ev0+=m;tried+=m;for(int j=0;j<m;j++){u64 q=pool[ids[j]].first;if(q>bs){if(best>=0)Q.push({bs,best});bs=q;best=ids[j];}else if(q)Q.push({q,ids[j]});}}
      if(best<0)break;Cd k=pool[best].second;pool[best].first=0;u64 id=co(k[0],k[1],k[2]);CB x=rep(id);u64 add=0;
      #pragma omp parallel for schedule(dynamic,1) reduction(+:add)
      for(int i=0;i<16;i++){CB a=conj(x,i),gg=conj(AX[k[3]*15].m,i);int ax=-1;for(int m=0;m<45;m++)if(AX[m].m.c==gg.c&&AX[m].m.e==gg.e)ax=m/15;if(ax<0)abort();
        ball(tw(a),fl(a),sl(a),ax,[&](u64 j){if(!(cov[j>>6]>>(j&63)&1)){u64 z=__atomic_fetch_or(&cov[j>>6],1ull<<(j&63),__ATOMIC_RELAXED);add+=!(z>>(j&63)&1);}});}
      unc-=add;n++;fprintf(o,"%lu %d\n",id,k[3]);if(n%100==0||!unc){printf("%d uncovered %lu (%.6f) last %lu evals %.0f %.0fs\n",n,unc,(double)unc/NCO,add,ev0,omp_get_wtime()-t0);fflush(stdout);fflush(o);}}
  }
  fclose(o);}
