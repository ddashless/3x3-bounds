// Positions with all six views open, solved within 25. usage: six plan SHARE NSHARES outdir seconds   (chunks cNNN.pk hold what r<=11 did not solve, 12 bytes each; cNNN.bin is the older format)
// One corner state per class under the 48 symmetries and inversion; every edge state that goes with it.
#include "six.h"
#include "corners.h"
#include <unistd.h>
#include <sys/stat.h>
#include <time.h>
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);double T0=omp_get_wtime();int sh=atoi(v[2]),ns=atoi(v[3]);string od=v[4];double lim=atof(v[5]);
 initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();initxor();initpar(v[1]);u8*cov=big<u8>(NCO/8+8);u64 op=opencount(cov);printf("open %lu = %.5f\n",op,(double)op/NCO);initjoin(cov);for(int p=0;p<12;p++)PT[p]=etype(p);corners();
 {mt19937_64 r(1);u64 bad=0;for(int i=0;i<200000;i++){CB x=idc();for(int j=0;j<30;j++)x=mulc(x,AX[r()%45].m);u64 k=coord(x);bad+=isopen(cov,k)!=isopen(cov,coord(conj(x,r()%16)));}if(bad){printf("cover not symmetric\n");return 1;}}
 const int CH=getenv("CH")?atoi(getenv("CH")):1000;int nch=(CREP.size()+CH-1)/CH;initbm(25,9,11);printf("ready %.0fs, %d chunks\n",omp_get_wtime()-T0,nch);
 const int GE=getenv("GE")?atoi(getenv("GE")):nch;vector<int> Q;for(int k=0;k<ns;k++){int s=(sh+k)%ns;vector<int> o;for(int g=s;g<GE;g+=ns)o.push_back(g);if(k)reverse(o.begin(),o.end());Q.insert(Q.end(),o.begin(),o.end());}

 // Queue version. A: chunks nobody has taken: list all steps of 50 corner states, publish the big ones as segments, solve the small ones.
 // B: segments of 131072 positions of the big steps, from all chunks. Claims are files; a double claim only wastes time. qjoin.py checks that everything is there.
 string sd=od+"/../seg/";mkdir(sd.c_str(),0777);auto age=[&](const string&f){struct stat t;return stat(f.c_str(),&t)?1e18:difftime(time(0),t.st_mtime);};
 auto put=[&](const string&f,const void*p,size_t n){string t=f+".w"+v[2];FILE*h=fopen(t.c_str(),"wb");if(!h||fwrite(p,1,n,h)!=n||fclose(h)||rename(t.c_str(),f.c_str())){perror("write");exit(2);}};
 const u64 SEG=131072;u64 tot=0,bad=0,kept=0;vector<St> AS,AI;vector<u32> AT;vector<u8> ok;
 auto list=[&](int k0){const int k2=min<int>(CREP.size(),k0+50);AS.clear();AI.clear();AT.clear();vector<vector<St>> PS(50),PI(50);
  #pragma omp parallel reduction(+:tot,bad,kept)
  {vector<Ed> A,B;vector<St> S,I;
   #pragma omp for schedule(dynamic,1)
   for(int it=k0;it<k2;it++){CB x=idc();u8 w[8];cstate(CREP[it],w);for(int i=0;i<8;i++)x.c[i]=w[i]/3,x.co[i]=w[i]%3;CB y=invc(x);int pc=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)pc^=x.c[j]<x.c[i];
     const Ccl&ka=CCL[clsidx(x.c.data(),x.co.data())],&kb=CCL[clsidx(y.c.data(),y.co.data())];edgelist(ka,A,false);edgelist(kb,B,true);S.clear();I.clear();
     // symmetries that keep this corner state: only the least position of each orbit is kept
     vector<pair<int,int>> SB;for(int inv=0;inv<2;inv++)for(int g=0;g<48;g++){CB t=conj(conj3(inv?y:x,g/16),g%16);if(t.c==x.c&&t.co==x.co)SB.push_back({inv,g});}u64 all=0,orb=0;double ts=omp_get_wtime();
     size_t i=0,j=0;while(i<A.size()&&j<B.size()){if(A[i].key<B[j].key){i++;continue;}if(A[i].key>B[j].key){j++;continue;}size_t i1=i,j1=j;while(i1<A.size()&&A[i1].key==A[i].key)i1++;while(j1<B.size()&&B[j1].key==B[j].key)j1++;
       for(size_t a=i;a<i1;a++)for(size_t b=j;b<j1;b++)perms(A[a],B[b],[&](const u8*at,const u8*eo){int q=0;for(int m=0;m<12;m++)for(int n=m+1;n<12;n++)q^=at[n]<at[m];if(q!=pc)return;CB z=x;for(int e=0;e<12;e++)z.e[e]=at[e],z.eo[e]=eo[e];all++;CB zi=invc(z);if(SB.size()>1){int fix=0;for(auto&h:SB){const CB&t=h.first?zi:z;int g=h.second,q=0;for(int e=0;e<12&&!q;e++){int p=EI[g][e];q=EV[g][e][t.e[p]*2+t.eo[p]]-(z.e[e]*2+z.eo[e]);}if(q<0)return;fix+=!q;}orb+=SB.size()/fix;}else orb++;S.push_back(mkst0(z));I.push_back(mkst0(zi));});
       i=i1;j=j1;}
     if(orb!=all){printf("orbit count wrong %lu %lu\n",orb,all);bad++;}tot+=all;kept+=S.size();for(size_t k=0;k<S.size();k+=17)for(int d=0;d<3;d++){u32 fs,tt;coordc(S[k],d,fs,tt);bad+=!isopen(cov,(u64)fs*2187+tt);coordc(I[k],d,fs,tt);bad+=!isopen(cov,(u64)fs*2187+tt);}
     PS[it-k0]=S;PI[it-k0]=I;}}
  // fixed order, so that a restart finds the same positions at the same places
  for(int q=0;q<50;q++){AS.insert(AS.end(),PS[q].begin(),PS[q].end());vector<St>().swap(PS[q]);AI.insert(AI.end(),PI[q].begin(),PI[q].end());vector<St>().swap(PI[q]);AT.resize(AS.size(),(u32)(k0+q));}
  ok.assign(AS.size(),0);if(bad){printf("recheck failed %lu\n",bad);exit(1);}};
 auto solve=[&](u64 s0,u64 s1,vector<u32>&out){
  #pragma omp parallel
  {Bt bt;
   #pragma omp for schedule(dynamic,1)
   for(size_t b=s0;b<s1;b+=256)bt.solve(&AS[b],&AI[b],min<size_t>(256,s1-b),&ok[b]);}
  for(size_t k=s0;k<s1;k++)if(!ok[k]){u64 w=0;for(int e=0;e<12;e++)w|=(u64)(AS[k].e[e]*2+AS[k].eo[e])<<(5*e);out.push_back(AT[k]);out.push_back((u32)w);out.push_back(w>>32);}};
 auto have=[&](int g){char b[32];snprintf(b,32,"/c%03d",g);return age(od+b+".pk")<1e17||age(od+b+".bin")<1e17;};
 mt19937 rn(getpid()*977+atoi(v[2])*131+time(0));Q.clear();for(int g=0;g<nch;g++)Q.push_back(g);shuffle(Q.begin(),Q.end(),rn);
 auto late=[&]{if(omp_get_wtime()-T0<lim)return false;puts("time limit");return true;};
 for(int round=0;round<2;round++)for(int g:Q){char b[32];snprintf(b,32,"%03d",g);string jb=sd+b+".job",cl=sd+b+".own",li=sd+b+".light";if(have(g)||age(li)<1e17||age(cl)<(round?1800:5400))continue;if(late())return 0;put(cl,v[2],1);double t=omp_get_wtime();
  vector<u32> J,out;u64 big=0,lt=0;tot=kept=0;for(int k0=g*CH;k0<min<int>(CREP.size(),(g+1)*CH);k0+=50){list(k0);u32 ns=AS.size()>SEG?(AS.size()+SEG-1)/SEG:0;J.push_back(k0);J.push_back(AS.size());J.push_back(ns);if(ns)big+=AS.size();else{solve(0,AS.size(),out);lt+=AS.size();}}
  put(jb,J.data(),J.size()*4);put(li,out.data(),out.size()*4);printf("LIGHT %d positions %lu kept %lu, small steps %lu (left %zu), big steps %lu, %.0fs\n",g,tot,kept,lt,out.size()/3,big,omp_get_wtime()-t);}
 puts("no chunk to take, now segments");
 for(int round=0;round<6;round++){u64 open=0,mine=0;shuffle(Q.begin(),Q.end(),rn);for(int g:Q){char b[48];snprintf(b,48,"%03d",g);if(have(g))continue;FILE*f=fopen((sd+b+".job").c_str(),"rb");if(!f){open++;continue;}vector<u32> J(4096);J.resize(fread(J.data(),4,4096,f)/3*3);fclose(f);
   for(size_t q=0;q<J.size();q+=3)if(J[q+2]){int cur=-1;int ns=J[q+2],o=rn()%ns;for(int w=0;w<ns;w++){int m=(w+o)%ns;snprintf(b,48,"%06u_%02d",J[q],m);string sf=sd+b+".s",sc=sd+b+".own";if(age(sf)<1e17)continue;open++;if(age(sc)<2400)continue;if(late())return 0;put(sc,v[2],1);double t=omp_get_wtime();
     if(cur<0){list(J[q]);if(AS.size()!=J[q+1]){printf("size differs %u\n",J[q]);return 1;}cur=1;}vector<u32> out;u64 e=min<u64>(AS.size(),(m+1)*SEG);solve(m*SEG,e,out);put(sf,out.data(),out.size()*4);mine++;printf("SEGMENT %u part %d of %d left %zu of %lu, %.0fs\n",J[q],m,ns,out.size()/3,e-m*SEG,omp_get_wtime()-t);}}}
  printf("round %d: open %lu, done here %lu\n",round,open,mine);if(!open)break;if(!mine)sleep(120);}
 puts("no segment left");}
