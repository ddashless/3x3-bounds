// ./sample GROUPS PER : random groups, random H elements B; writes explicit turn sequences X A W = B with |W| <= 15 for check_sample.py to replay.
#include "pos.h"
static int distk(u64 k){int fs=k/2187;return (int)(ET[(u64)fsc[fs]*2187+tws[fss[fs]][k%2187]].w[2]>>26);}
static u64 lidx(const CB&x){return leafidx(root(x).p);}
static int hd(u64 i){u64 h=hh(i);while(HTB[h]!=~0ull&&HTB[h]>>3!=i)h=(h+1)&HTM_;return HTB[h]==~0ull?99:(int)(HTB[h]&7);}
static vector<int> Hm;static bool dfs(const CB&z,u64 k,int r,int SB,vector<int>&w){ // r turns into H, then at most SB turns inside H
  if(r==0){if(k!=co(0,0,c4i[0xF00]))return false;int d=hd(lidx(z));if(d>SB)return false;CB y=z;while(d){for(int m:Hm){CB q=mulc(y,AX[m].m);if(hd(lidx(q))<d){w.push_back(m);y=q;d=hd(lidx(q));break;}}}return true;}
  int t=k%2187,f=k/2187%2048,s=k/2187/2048;for(int m=0;m<45;m++){if(w.size()&&AX[w.back()].ax==AX[m].ax)continue;u64 q=co(TT[m][t],FT[m][f],ST[m][s]);if(distk(q)>r-1)continue;w.push_back(m);if(dfs(mulc(z,AX[m].m),q,r-1,SB,w))return true;w.pop_back();}return false;}
int main(int c,char**v){initcube();initc4();inittab();initidx();initmetric(2);initpos();for(int m=0;m<45;m++)if(inH(AX[m]))Hm.push_back(m);
  HTM_=(1<<25)-1;HTB.assign(HTM_+1,~0ull);auto put=[&](u64 i,int d){u64 h=hh(i);while(HTB[h]!=~0ull){if(HTB[h]>>3==i)return false;h=(h+1)&HTM_;}HTB[h]=i<<3|d;return true;};
  {vector<__m256i> F{root(idc()).p};put(leafidx(F[0]),0);for(int d=1;d<=7;d++){vector<__m256i> G;for(auto&p:F)for(int m:Hm){__m256i q=_mm256_shuffle_epi8(MP[m],p);if(put(leafidx(q),d))G.push_back(q);}F.swap(G);fprintf(stderr,"H at exactly %d: %zu\n",d,F.size());}}
  vector<pair<int,vector<int>>> pl;{ifstream f("planwords.txt");string l;while(getline(f,l)){istringstream s(l);int i,ax,n;s>>i>>ax>>n;vector<int> w;while(n--){int x,a,b;s>>x>>a>>b;w.push_back(x*15+a*4+b-1);}pl.push_back({ax,w});}}
  mt19937_64 r(2026);FILE*o=fopen("sample.txt","w");int G=atoi(v[1]),P=atoi(v[2]);u64 tot=0,open=0;
  for(int g=0;g<G;g++){auto&[ax,X]=pl[r()%pl.size()];CB x=idc();for(int m:X)x=mulc(x,AX[m].m);unordered_map<u64,pair<vector<int>,CB>> B;vector<u64> L;
    for(int k=0;k<P;k++){vector<int> w;CB b=idc();while(w.size()<60){int m=Hm[r()%Hm.size()];if(w.size()&&AX[w.back()].ax==AX[m].ax)continue;w.push_back(m);b=mulc(b,AX[m].m);}u64 i=lidx(b);if(B.count(i))continue;B[i]={w,b};L.push_back(i);}
    tot+=L.size();for(int rr=6;rr<=12&&L.size();rr++)for(int a=-1;a<15&&L.size();a++)for(int d=0;d<5&&L.size();d++){vector<u64> old=L;int cc=d<2?d+1:d-2,inv=d>=2;pass(L,x,a<0?45:ax*15+a,cc,inv,rr,min(7,15-rr));set<u64> still(L.begin(),L.end());
        for(u64 i:old)if(!still.count(i)){CB y=a<0?x:mulc(x,AX[ax*15+a].m);CB p=mulc(invc(y),B[i].second);CB z=conj3(inv?p:invc(p),cc);vector<int> w;if(!dfs(z,coord(z),rr,min(7,15-rr),w))abort();
          // z w = 1, so the turned-back word gives p^-1 (inv) or p
          vector<int> u;for(int m:w){int q=0;while(mvc[cc][q]!=m)q++;u.push_back(q);}
          if(inv){reverse(u.begin(),u.end());for(int&m:u)m=AX[m].ax*15+((4-AX[m].a)&3)*4+((4-AX[m].b)&3)-1;}
          auto pr=[&](const vector<int>&q){fprintf(o,"%zu",q.size());for(int m:q)fprintf(o," %d",m);fprintf(o,"\n");};pr(X);vector<int> A;if(a>=0)A.push_back(ax*15+a);pr(A);pr(u);pr(B[i].first);}}
    open+=L.size();}
  fclose(o);printf("groups %d, positions %lu, open %lu\n",G,tot,open);}
