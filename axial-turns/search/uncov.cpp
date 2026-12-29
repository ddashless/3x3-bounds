// Greedy list of cliques (coset x, axis) so that every coset is within 3 turns of a member of a chosen clique or of one of its 16 images.
#include "cover.h"
static u64*cov;struct C3{u8 v;};static vector<array<int,3>> Wd; // canonical words of up to 3 turns
struct Ev{vector<u64> h;vector<u32> ep;u32 e=0;Ev():h(1<<21),ep(1<<21,0){}bool ins(u64 k){u64 i=(k*0x9E3779B97F4A7C15ull)>>43;while(ep[i]==e){if(h[i]==k)return false;i=(i+1)&((1<<21)-1);}ep[i]=e;h[i]=k;return true;}};
template<class F>static void ball(int t,int f,int s,int ax,F fn){ // all cosets within 3 turns of the 16 members
  struct N{int t,f,s,a;};vector<N> L{{t,f,s,-1}};for(int m=ax*15;m<ax*15+15;m++)L.push_back({TT[m][t],FT[m][f],ST[m][s],-1});for(auto&n:L){n.a=ax;fn(co(n.t,n.f,n.s));}
  for(int d=0;d<3;d++){vector<N> M;M.reserve(L.size()*(d<2?30:0));for(auto&n:L)for(int m=0;m<45;m++)if(m/15!=n.a){N q{TT[m][n.t],FT[m][n.f],ST[m][n.s],m/15};fn(co(q.t,q.f,q.s));if(d<2)M.push_back(q);}L.swap(M);}}


// ./uncov plan.txt out.txt line line ... : blocks (one per symmetry class) not covered when these plan lines are left out
int main(int c,char**v){initcube();initc4();inittab();set<int> ex;for(int i=3;i<c;i++)ex.insert(atoi(v[i]));cov=big<u64>(NCO/64+1);for(u64 i=NCO;i<(NCO/64+1)*64;i++)cov[i>>6]|=1ull<<(i&63);
  ifstream f(v[1]);u64 id;int a0,n=0;while(f>>id>>a0){if(ex.count(n++))continue;CB x=rep(id);
      #pragma omp parallel for schedule(dynamic,1)
      for(int i=0;i<16;i++){CB a=conj(x,i),gg=conj(AX[a0*15].m,i);int ax=-1;for(int m=0;m<45;m++)if(AX[m].m.c==gg.c&&AX[m].m.e==gg.e)ax=m/15;if(ax<0)abort();
        ball(tw(a),fl(a),sl(a),ax,[&](u64 j){if(!(cov[j>>6]>>(j&63)&1))__atomic_fetch_or(&cov[j>>6],1ull<<(j&63),__ATOMIC_RELAXED);});}}
  u64 tot=0,cl=0;ofstream o(v[2]);for(u64 k=0;k<NCO;k++)if(!(cov[k>>6]>>(k&63)&1)){tot++;CB x=rep(k);u64 m=~0ull;for(int i=0;i<16;i++)m=min(m,coord(conj(x,i)));if(m==k){o<<k<<"\n";cl++;}}
  printf("lines %d left out %zu: open blocks %lu, classes %lu\n",n,ex.size(),tot,cl);}
