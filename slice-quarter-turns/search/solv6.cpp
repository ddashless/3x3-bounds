// Solve what the six-view step left, with r 12..13, from a shared queue. usage: solv6 indir outdir segdir NAME seconds
// Pieces of 65536 positions; claims are files, a double claim only wastes time. A chunk's cNNN.end (still open positions, St pairs) is written once all its pieces are there.
#include "solv.h"
#include "posq.h"
#include "corners.h"
#include <sys/stat.h>
#include <unistd.h>
#include <time.h>
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);if(c<6){puts("usage");return 1;}double T0=omp_get_wtime();string id=v[1],od=v[2],sd=v[3],me=v[4];double lim=atof(v[5]);mkdir(sd.c_str(),0777);
 initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();corners();initbm(25,12,13);printf("ready %.0fs\n",omp_get_wtime()-T0);
 auto age=[&](const string&f){struct stat t;return stat(f.c_str(),&t)?1e18:difftime(time(0),t.st_mtime);};
 auto put=[&](const string&f,const void*p,size_t n){string t=f+".w"+me;FILE*h=fopen(t.c_str(),"wb");if(!h||fwrite(p,1,n,h)!=n||fclose(h)||rename(t.c_str(),f.c_str())){perror("write");exit(2);}};
 auto num=[](const char*p,int g){char b[16];snprintf(b,16,p,g);return string(b);};
 const size_t SEG=65536;mt19937 rn(getpid()*977+time(0));vector<int> Q;for(int g=0;g<935;g++)Q.push_back(g);
 for(int round=0;round<200;round++){int open=0,busy=0,mine=0;shuffle(Q.begin(),Q.end(),rn);for(int g:Q){string en=od+num("/c%03d.end",g);if(age(en)<1e17)continue;open++;
   vector<St> S,I;string b=id+num("/c%03d",g);size_t bytes;if(FILE*f=fopen((b+".pk").c_str(),"rb")){fseek(f,0,2);bytes=ftell(f);rewind(f);if(bytes%12||!bytes){printf("bad file %d\n",g);return 3;}u32 q[3];while(fread(q,4,3,f)==3){CB x=idc();u8 w[8];if(q[0]>=CREP.size())abort();cstate(CREP[q[0]],w);for(int i=0;i<8;i++)x.c[i]=w[i]/3,x.co[i]=w[i]%3;u64 e=q[1]|(u64)q[2]<<32;for(int i=0;i<12;i++){x.e[i]=(e>>(5*i)&31)/2;x.eo[i]=e>>(5*i)&1;}S.push_back(mkst0(x));I.push_back(mkst0(invc(x)));}fclose(f);if(S.size()!=bytes/12){printf("short read %d\n",g);return 3;}}
   else if(FILE*f=fopen((b+".bin").c_str(),"rb")){fseek(f,0,2);bytes=ftell(f);rewind(f);St q[2];while(fread(q,sizeof(St),2,f)==2)S.push_back(q[0]),I.push_back(q[1]);fclose(f);if(S.size()*128!=bytes){printf("short read %d\n",g);return 3;}}
   else{printf("chunk %d missing\n",g);return 3;}
   int n=(S.size()+SEG-1)/SEG,o=rn()%max(n,1);for(int w=0;w<n;w++){int m=(w+o)%n;string sf=sd+num("/%03d",g)+num("_%02d",m);if(age(sf+".e")<1e17)continue;if(age(sf+".own")<2400){busy++;continue;}if(omp_get_wtime()-T0>lim){puts("time limit");return 0;}
     put(sf+".own",me.data(),me.size());double t=omp_get_wtime();size_t a=m*SEG,e=min(S.size(),a+SEG);vector<u8> ok(e-a,0);
     #pragma omp parallel
     {Bt bt;
      #pragma omp for schedule(dynamic,1)
      for(size_t k=a;k<e;k+=64)bt.solve(&S[k],&I[k],min<size_t>(64,e-k),&ok[k-a]);}
     vector<St> r;for(size_t k=a;k<e;k++)if(!ok[k-a])r.push_back(S[k]),r.push_back(I[k]);u64 h[3]={S.size(),(u64)m,e-a};vector<u8> z((u8*)h,(u8*)(h+3));if(r.size())z.insert(z.end(),(u8*)r.data(),(u8*)(r.data()+r.size()));put(sf+".e",z.data(),z.size());mine++;printf("PIECE %d part %d of %d, open %zu of %zu, %.0fs\n",g,m,n,r.size()/2,e-a,omp_get_wtime()-t);}
   vector<u8> all;bool full=true;for(int m=0;m<n&&full;m++){FILE*f=fopen((sd+num("/%03d",g)+num("_%02d",m)+".e").c_str(),"rb");u64 h[3];if(!f){full=false;break;}if(fread(h,8,3,f)!=3||h[0]!=S.size()||h[1]!=(u64)m||h[2]!=min(S.size(),(m+1)*SEG)-m*SEG){printf("bad piece %d %d\n",g,m);return 3;}St q[2];while(fread(q,sizeof(St),2,f)==2)all.insert(all.end(),(u8*)q,(u8*)(q+2));fclose(f);}
   if(full&&age(en)>1e17){put(en,all.data(),all.size());printf("CHUNK %d positions %zu open %zu\n",g,S.size(),all.size()/128);}}
  printf("round %d: chunks open %d, pieces with others %d, done here %d\n",round,open,busy,mine);if(!open){puts("ALL CHUNKS DONE");return 0;}if(omp_get_wtime()-T0>lim){puts("time limit");return 0;}if(!mine)sleep(90);}}
