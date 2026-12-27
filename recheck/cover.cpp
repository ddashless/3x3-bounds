// Which blocks do the lines of the list cover? Reads the list; optional second file: ids to leave out.
#define NOAVX
#include "re.h"
#include <array>
#include <set>
int main(int c,char**v){initMoves();initCoords();set<string>skip;if(c>2){FILE*f=fopen(v[2],"r");char b[64];while(fscanf(f,"%63s",b)==1)skip.insert(b);}
 u8*L=big(NC);
 #pragma omp parallel for
 for(u64 i=0;i<NC;i+=4096)memset(L+i,9,min<u64>(4096,NC-i));
 // the 16 symmetries as signed coordinate permutations that keep the z axis; faces +x R,-x L,+y B,-y F,+z U,-z D
 vector<array<int,96>> mm; // image of every move id
 static const int DIR[6][2]={{2,1},{2,-1},{1,-1},{1,1},{0,-1},{0,1}}; // U D F B L R as (axis,sign)
 for(int sw=0;sw<2;sw++)for(int s=0;s<8;s++){int ax[3]={sw?1:0,sw?0:1,2},sg[3]={s&1?-1:1,s&2?-1:1,s&4?-1:1};bool mir=(sw+(s&1)+(s>>1&1)+(s>>2&1))&1;array<int,96>a{};
  auto face=[&](int f){int x=DIR[f][0],d=DIR[f][1];int nx=ax[x],nd=d*sg[x];for(int g=0;g<6;g++)if(DIR[g][0]==nx&&DIR[g][1]==nd)return g;abort();};
  for(int k=0;k<48;k++){int x=k/16,t[2]={k>>2&3,k&3},r=0;for(int j=0;j<2;j++){int g=face(2*x+j),q=mir?(4-t[j])&3:t[j];r=(g/2)*16|(r&15)|(g&1?q:q<<2);}a[k]=r;}mm.push_back(a);}
 // sanity: the map respects products (relations of the group): (images commute with evaluation order) checked on orders of random words
 for(auto&a:mm){CHECK(a[0]/16==0);for(int t=0;t<200;t++){Cube x=ident(),y=ident();int l=2+rand()%6;for(int i=0;i<l;i++){int k=rand()%48;x=mul(x,M[k]);y=mul(y,M[a[k]]);}
   auto ord=[](Cube z){Cube e=ident(),w=z;int n=1;while(memcmp(&w,&e,sizeof e))w=mul(w,z),n++;return n;};CHECK(ord(x)==ord(y));
   CHECK((coOf(x)==0&&eoOf(x)==0&&slOf(x)==slOf(ident()))==(coOf(y)==0&&eoOf(y)==0&&slOf(y)==slOf(ident())));}}
 FILE*f=fopen(v[1],"r");CHECK(f);char line[4096];vector<u64>st,sg;long ng=0,ns=0;
 while(fgets(line,4096,f)){char id[64];int ax,n,p=0,q;CHECK(sscanf(line,"%63s %d %d%n",id,&ax,&n,&p)==3);if(skip.count(id))continue;vector<int>w;for(int i=0;i<n;i++){int a,b,d;CHECK(sscanf(line+p,"%d %d %d%n",&a,&b,&d,&q)==3);p+=q;w.push_back(moveOf(a,b,d));}
  (ax<0?ns:ng)++;for(auto&a:mm){Cube X=ident();for(int m:w)X=mul(X,M[a[m]]);
   if(ax<0)sg.push_back(cidx(coOf(X),slOf(X),eoOf(X)));else{int g=a[axisOf(ax)*16+5]/16;for(int k=g*16;k<g*16+16;k++){Cube Y=mul(X,M[k]);st.push_back(cidx(coOf(Y),slOf(Y),eoOf(Y)));}}}}
 for(u64 i:st)L[i]=0;u64 left=0;
 for(int d=0;d<3;d++){u64 nw=0;
  #pragma omp parallel for collapse(2) schedule(dynamic,64) reduction(+:nw)
  for(int c=0;c<2187;c++)for(int s=0;s<495;s++){u8*row=L+cidx(c,s,0);
   if(d<2){for(int o=0;o<2048;o++)if(row[o]==d)for(int k=0;k<48;k++)if(k&15){u8*p=L+cidx(coM[k][c],slM[k][s],eoM[k][o]);u8 x=9;if(*p==9&&__atomic_compare_exchange_n(p,&x,(u8)(d+1),false,__ATOMIC_RELAXED,__ATOMIC_RELAXED))nw++;}}
   else for(int k=0;k<48;k++)if(k&15){const u8*r2=L+cidx(coM[k][c],slM[k][s],0);for(int o=0;o<2048;o++)if(row[o]==9&&r2[eoM[k][o]]==2){row[o]=3;nw++;}}}
  printf("reached at %d moves: %llu\n",d+1,(unsigned long long)nw);}
 u64 g0=0;
 #pragma omp parallel for reduction(+:left,g0)
 for(u64 i=0;i<NC;i++)left+=L[i]==9,g0+=L[i]==0;
 printf("groups %ld singles %ld symmetries %zu; start blocks %llu; open before singles %llu\n",ng,ns,mm.size(),(unsigned long long)g0,(unsigned long long)left);
 u64 cl=0;for(u64 i:sg)if(L[i]==9)L[i]=4,cl++;
 printf("closed by singles %llu; still open %llu of %llu\n",(unsigned long long)cl,(unsigned long long)(left-cl),(unsigned long long)NC);}
