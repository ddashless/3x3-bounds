// usage: run list log part parts [seconds]   -- checks lines of the owner's list; one log line each; finished ids are skipped
#include "re.h"
int main(int c,char**v){CHECK(c>=5);double T0=now();int part=atoi(v[3]),parts=atoi(v[4]);double maxs=c>5?atof(v[5]):1e18;
 vector<string>done;{FILE*f=fopen(v[2],"r");char b[4096];if(f){while(fgets(b,4096,f)){char id[64],ok[64];if(sscanf(b,"%63s %63s",id,ok)==2&&!strcmp(ok,"ok"))done.push_back(id);}fclose(f);}}
 sort(done.begin(),done.end());initAll();initNear();initDetours();
 FILE*f=fopen(v[1],"r");CHECK(f);FILE*lg=fopen(v[2],"a");CHECK(lg);char line[4096];long ln=-1;
 while(fgets(line,4096,f)){ln++;if(ln%parts!=part)continue;if(now()-T0>maxs)break;
  char ids[64];int ax,n,p=0,q;CHECK(sscanf(line,"%63s %d %d%n",ids,&ax,&n,&p)==3);if(binary_search(done.begin(),done.end(),string(ids)))continue;
  Cube X=ident();for(int i=0;i<n;i++){int a,b,d;CHECK(sscanf(line+p,"%d %d %d%n",&a,&b,&d,&q)==3);p+=q;X=mul(X,M[moveOf(a,b,d)]);}{int z;CHECK(sscanf(line+p,"%d",&z)!=1);}
  vector<Cube>roots;int g=-1,lim=19;if(ax<0)roots.push_back(X);else{lim=15;g=axisOf(ax);for(int k=g*16;k<g*16+16;k++)roots.push_back(mul(X,M[k]));}
  double t=now(),ts=0;const char*st="FAIL";bool capped=false;u64 left=0,un=0,dt=0;int lev=-1,D=11,mx=0;string cs;
  wordCap=30000000;for(;D<=12;D++,wordCap=~0ull){vector<u64>cnt;u16*S;lev=runBlock(roots,g,D,lim,left,S,true,&cnt);cs.clear();for(size_t i=D;i<cnt.size();i++)cs+=" "+to_string(NH-cnt[i]);
   if(wordCap!=~0ull&&D<11)capped=true;
   if(lev>=0){st="ok";break;}
   if(left>(capped?20000:100000)&&D<12)continue;
   vector<u64>op;for(u64 i=0;i<NW;i++)if(S[i]!=0xfff)for(int b=0;b<12;b++)if(!(S[i]>>b&1))op.push_back(i*12+b);CHECK(op.size()==left);
   un=0;dt=0;ts=now();
   #pragma omp parallel for schedule(dynamic,1) reduction(+:un,dt) reduction(max:mx)
   for(size_t i=0;i<op.size();i++){int w;vector<int>path;if(detour(fromIdx(op[i]/12,op[i]%12)))dt++;else if(reach(roots,fromIdx(op[i]/12,op[i]%12),lim,D+1<lim?11:lim,w,path))mx=max(mx,(int)path.size());else un++;}
   if(!un){st="ok";break;}}
  fprintf(lg,"%s %s ax %d n %d D %d level %d open%s left %llu detour %llu solved_max %d unsolved %llu %.1fs direct %.1fs\n",ids,st,ax,n,min(D,12),lev,cs.c_str(),(unsigned long long)left,(unsigned long long)dt,mx,(unsigned long long)un,now()-t,ts?now()-ts:0.);fflush(lg);
  if(strcmp(st,"ok"))fprintf(stderr,"FAILED %s\n",ids);}
 fprintf(stderr,"part finished or time up\n");}
