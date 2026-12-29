// Finds turn words for the positions drawn by samples.cpp; replay.cpp checks the words with separate code.
// usage: wit T rlo rhi in.txt out.txt [plan.txt: also check that the six-view join lists each position]
#include "six.h"
#include "corners.h"
static vector<int> HM;static vector<int> HCOST;static vector<__m256i> HP;static unordered_map<u64,u8> NEAR;static const int ND=6;
static CB cbof(__m256i p){u8 b[32];_mm256_storeu_si256((__m256i*)b,p);CB x=idc();for(int i=0;i<12;i++)x.e[i]=b[i];for(int i=0;i<8;i++)x.c[i]=b[16+i];return x;}
static bool desc(__m256i P,int k,vector<int>&w){auto it=NEAR.find(leafidx(P));if(it!=NEAR.end()&&it->second<=k&&it->second==0)return true;if(k<=0)return false;if(k<=ND&&it==NEAR.end())return false;if(it!=NEAR.end()&&it->second>k)return false;int d=it!=NEAR.end()?it->second:99;
  for(size_t m=0;m<HM.size();m++){int c=HCOST[m];if(c>k)continue;__m256i Q=_mm256_shuffle_epi8(HP[m],P);u64 x=leafidx(Q);if(d<99){auto q=NEAR.find(x);if(q==NEAR.end()||q->second!=d-c)continue;}else{int r=RLO+0;(void)r;}w.push_back(HM[m]);
    bool go=true;if(d==99){int kk=k-c;for(int r=RLO;r<=RHI;r++)if(TGT-r==kk)go=BM[r][x>>3]>>(x&7)&1;}
    if(go&&desc(Q,k-c,w))return true;w.pop_back();}return false;}
struct Dfs{vector<int> w,h;u64 leaves=0;int r0;bool go(u32 fs,u32 t,__m256i P,int r,int last){int s;u32 e=(fsx[fs]>>4)*2187;s=fsx[fs]&15;Entry&E=ET[(u64)e+tws[s][t]];unsigned __int128 v=E.w[0]|(unsigned __int128)E.w[1]<<32|(unsigned __int128)E.w[2]<<64;int d=(int)(v>>90);if(d>r)return false;
   if(r==0){leaves++;u64 x=leafidx(P);if(!(BM[r0][x>>3]>>(x&7)&1))return false;h.clear();if(!desc(P,TGT-r0,h)){puts("table says yes, no word found");exit(1);}return true;}
   if(r==1&&d==0)return false;
   for(u64 m=nxtc[0][last];m;m&=m-1){int j=__builtin_ctzll(m);u32 f=fs,tt=t;stepc(f,tt,j);w.push_back(GX[j]);if(go(f,tt,_mm256_shuffle_epi8(MP[j],P),r-1,lastup[last][j]))return true;w.pop_back();}
   return false;}};
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);double T0=omp_get_wtime();int T=atoi(v[1]),lo=atoi(v[2]),hi=atoi(v[3]);initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();corners();
 vector<CB> Q;vector<array<int,48>> raw;{ifstream f(v[4]);array<int,48> a;while(f>>a[0]){for(int i=1;i<48;i++)f>>a[i];CB x;for(int i=0;i<8;i++)x.c[i]=a[3*i]/3,x.co[i]=a[3*i]%3;for(int i=0;i<12;i++)x.e[i]=(a[24+2*i]-24)/2,x.eo[i]=a[24+2*i]%2;Q.push_back(x);raw.push_back(a);}}printf("%zu positions\n",Q.size());
 if(c>6){initxor();initpar(v[6]);u8*cov=big<u8>(NCO/8+8);printf("open %lu\n",opencount(cov));initjoin(cov);for(int p=0;p<12;p++)PT[p]=etype(p);int in=0;u64 all=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:in,all)
  for(size_t i=0;i<Q.size();i++){u32 best=~0u;CB z=idc();for(int inv=0;inv<2;inv++)for(int g=0;g<48;g++){CB t=conj(conj3(inv?invc(Q[i]):Q[i],g/16),g%16);u8 w[8];for(int k=0;k<8;k++)w[k]=t.c[k]*3+t.co[k];u32 k=cidx(w);if(k<best)best=k,z=t;}
    if(!binary_search(CREP.begin(),CREP.end(),best)){puts("class not listed");continue;}CB y=invc(z);vector<Ed> A,B;edgelist(CCL[clsidx(z.c.data(),z.co.data())],A,false);edgelist(CCL[clsidx(y.c.data(),y.co.data())],B,true);bool f=false;size_t a=0,b=0;
    while(a<A.size()&&b<B.size()){if(A[a].key<B[b].key){a++;continue;}if(A[a].key>B[b].key){b++;continue;}size_t a1=a,b1=b;while(a1<A.size()&&A[a1].key==A[a].key)a1++;while(b1<B.size()&&B[b1].key==B[b].key)b1++;for(size_t p=a;p<a1;p++)for(size_t q=b;q<b1;q++)perms(A[p],B[q],[&](const u8*at,const u8*eo){all++;f|=!memcmp(at,z.e.data(),12)&&!memcmp(eo,z.eo.data(),12);});a=a1;b=b1;}
    in+=f;}
  printf("listed by the six-view join: %d of %zu (looked through %lu)  %.0fs\n",in,Q.size(),all,omp_get_wtime()-T0);}
 TGT=T;initbm(T,lo,hi);printf("tables %.0fs\n",omp_get_wtime()-T0);
 for(int m=0;m<45;m++)if(coord(AX[m].m)==coord(idc())){HM.push_back(m);HCOST.push_back(costS(AX[m]));HP.push_back(permv(AX[m].m));}
 {vector<vector<__m256i>> L(ND+1);__m256i I=permv(idc());NEAR[leafidx(I)]=0;L[0]={I};for(int d=1;d<=ND;d++)for(size_t m=0;m<HM.size();m++)if(HCOST[m]<=d)for(auto&p:L[d-HCOST[m]]){__m256i q=_mm256_shuffle_epi8(HP[m],p);if(NEAR.emplace(leafidx(q),d).second)L[d].push_back(q);}printf("near table %zu, %zu turns inside H\n",NEAR.size(),HM.size());}
 vector<string> out(Q.size());int un=0;u64 lv=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:un,lv)
 for(size_t i=0;i<Q.size();i++){bool ok=false;Dfs D;CB I=invc(Q[i]);for(int r=lo;r<=hi&&!ok;r++)for(int d=0;d<6&&!ok;d++){CB z=conj3(d>=3?I:Q[i],d%3);D.w.clear();D.r0=r;if(!D.go(sl(z)*2048+fl(z),tw(z),permv(z),r,45))continue;ok=true;
     vector<int> w=D.w;w.insert(w.end(),D.h.begin(),D.h.end());vector<int> u;for(int m:w){int k=0;while(mvc[d%3][k]!=m)k++;u.push_back(k);}
     vector<array<int,3>> s;for(int m:u){auto g=AX[m];int a=g.a,b=(4-g.b)%4;if(costS(g)==1)s.push_back({g.ax,a,b});else{ // cost 2: split into two single turns
         bool f=false;for(auto x:vector<pair<int,int>>{{1,0},{3,0},{0,1},{0,3},{1,1},{3,3}})for(auto y:vector<pair<int,int>>{{1,0},{3,0},{0,1},{0,3},{1,1},{3,3}})if(!f&&(x.first+y.first)%4==a&&(x.second+y.second)%4==b){s.push_back({g.ax,x.first,x.second});s.push_back({g.ax,y.first,y.second});f=true;}if(!f)abort();}}
     if(d>=3){reverse(s.begin(),s.end());for(auto&x:s)x[1]=(4-x[1])%4,x[2]=(4-x[2])%4;}
     string o;for(int x:raw[i])o+=to_string(x)+" ";o+=to_string(s.size());for(auto&x:s)o+=" "+to_string(x[0])+" "+to_string(x[1])+" "+to_string(x[2]);out[i]=o+"\n";}
   lv+=D.leaves;if(!ok){un++;
     #pragma omp critical
     {printf("NOT SOLVED %zu\n",i);}}}
 ofstream o(v[5]);for(auto&s:out)o<<s;printf("solved %zu, not solved %d, end tests %lu, %.0fs\n",Q.size()-un,un,lv,omp_get_wtime()-T0);}
