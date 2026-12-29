// Solve what the six-view step left, with r 12..13. usage: solv4 indir SHARE NSHARES outdir seconds [max positions per file]
// Reads cNNN.pk (packed) and cNNN.bin (St pairs); writes cNNN.end with the positions that are still open (St pairs, empty if none).
#include "solv.h"
#include "posq.h"
#include "corners.h"
#include <sys/stat.h>
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);double T0=omp_get_wtime();string id=v[1],od=v[4];int sh=atoi(v[2]),ns=atoi(v[3]);double lim=atof(v[5]);size_t mx=c>6?atoll(v[6]):~0ull;
 initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();corners();{const char*a=getenv("RLO"),*b=getenv("RHI");initbm(25,a?atoi(a):12,b?atoi(b):13);};printf("ready %.0fs\n",omp_get_wtime()-T0);
 vector<int> Q;for(int k=0;k<ns;k++){int s=(sh+k)%ns;vector<int> o;for(int g=s;g<935;g+=ns)o.push_back(g);if(k)reverse(o.begin(),o.end());Q.insert(Q.end(),o.begin(),o.end());}
 double last=60;int miss=0;for(int g:Q){char b[16];snprintf(b,16,"/c%03d",g);struct stat sb;string fn=od+b+string(".end");if(!stat(fn.c_str(),&sb))continue;double t=omp_get_wtime();if(t-T0+last*1.5>lim){puts("time limit");return 0;}
  vector<St> S,I;if(FILE*f=fopen((id+b+".pk").c_str(),"rb")){u32 q[3];while(fread(q,4,3,f)==3){CB x=idc();u8 w[8];if(q[0]>=CREP.size())abort();cstate(CREP[q[0]],w);for(int i=0;i<8;i++)x.c[i]=w[i]/3,x.co[i]=w[i]%3;u64 e=q[1]|(u64)q[2]<<32;for(int i=0;i<12;i++){x.e[i]=(e>>(5*i)&31)/2;x.eo[i]=e>>(5*i)&1;}S.push_back(mkst0(x));I.push_back(mkst0(invc(x)));}fclose(f);}
  else if(FILE*f=fopen((id+b+".bin").c_str(),"rb")){St q[2];while(fread(q,sizeof(St),2,f)==2)S.push_back(q[0]),I.push_back(q[1]);fclose(f);}
  else{miss++;continue;}
  size_t n=min(S.size(),mx);vector<u8> ok(n,0);
  #pragma omp parallel
  {Bt bt;
   #pragma omp for schedule(dynamic,1)
   for(size_t k=0;k<n;k+=64)bt.solve(&S[k],&I[k],min<size_t>(64,n-k),&ok[k]);}
  vector<St> o;for(size_t k=0;k<n;k++)if(!ok[k])o.push_back(S[k]),o.push_back(I[k]);last=omp_get_wtime()-t;printf("SOLVED %d positions %zu of %zu open %zu %.0fs\n",g,n,S.size(),o.size()/2,last);
  if(n<S.size())continue;string tmp=fn+".part"+to_string(sh);FILE*f=fopen(tmp.c_str(),"wb");if(!f||fwrite(o.data(),sizeof(St),o.size(),f)!=o.size()||fclose(f)||rename(tmp.c_str(),fn.c_str())){perror("write");return 2;}}
 printf("no file left, %d missing\n",miss);}
