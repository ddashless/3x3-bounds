// Positions with all six views open, solved within 25. usage: six plan SHARE NSHARES outdir seconds   (chunks cNNN.pk hold what r<=11 did not solve, 12 bytes each; cNNN.bin is the older format)
// One corner state per class under the 48 symmetries and inversion; every edge state that goes with it.
#include "six.h"
#include "corners.h"
#include <unistd.h>
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);double T0=omp_get_wtime();int sh=atoi(v[2]),ns=atoi(v[3]);string od=v[4];double lim=atof(v[5]);
 initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();initxor();initpar(v[1]);u8*cov=big<u8>(NCO/8+8);u64 op=opencount(cov);printf("open %lu = %.5f\n",op,(double)op/NCO);initjoin(cov);for(int p=0;p<12;p++)PT[p]=etype(p);corners();
 {mt19937_64 r(1);u64 bad=0;for(int i=0;i<200000;i++){CB x=idc();for(int j=0;j<30;j++)x=mulc(x,AX[r()%45].m);u64 k=coord(x);bad+=isopen(cov,k)!=isopen(cov,coord(conj(x,r()%16)));}if(bad){printf("cover not symmetric\n");return 1;}}
 const int CH=getenv("CH")?atoi(getenv("CH")):1000;int nch=(CREP.size()+CH-1)/CH;initbm(25,9,11);printf("ready %.0fs, %d chunks\n",omp_get_wtime()-T0,nch);
 const int GE=getenv("GE")?atoi(getenv("GE")):nch;vector<int> Q;for(int k=0;k<ns;k++){int s=(sh+k)%ns;vector<int> o;for(int g=s;g<GE;g+=ns)o.push_back(g);if(k)reverse(o.begin(),o.end());Q.insert(Q.end(),o.begin(),o.end());}
 // G=chunk K0=first K1=end (steps of 50, below 1000): only these corner states of one chunk, to cNNN_KKK.piece; the pieces are joined by hand
 const int GG=getenv("G")?atoi(getenv("G")):-1,K0=getenv("K0")?atoi(getenv("K0")):0,K1=getenv("K1")?atoi(getenv("K1")):1000;// P0, P1 (percent): only this range of the positions of a single step of 50
 const int P0=getenv("P0")?atoi(getenv("P0")):0,P1=getenv("P1")?atoi(getenv("P1")):100;if((P0||P1!=100)&&(GG<0||K1!=K0+50||P0<0||P0>=P1||P1>100))return 3;const bool PP=P0||P1!=100;
 if(GG>=0){if(K0%50||K1%50||K0>=K1||K1>1000)return 3;Q={GG};}
 double last=60;for(int g:Q){char b[32];snprintf(b,32,CH==1000?"/c%03d":"/s%06d",g);string fn=od+b+string(".pk");if(GG>=0){char e[24];snprintf(e,24,"_%03d.piece",K0);if(PP)snprintf(e,24,"_%03dp%02d.piece",K0,P0);fn=od+b+e;}struct stat sb;if(!stat(fn.c_str(),&sb)||!stat((od+b+string(".bin")).c_str(),&sb))continue;double t=omp_get_wtime();if(t-T0+last*1.3>lim){puts("time limit");return 0;}
  u64 tot=0,bad=0,kept=0;vector<St> AS,AI;vector<u32> AT;int k1=min<int>(CREP.size(),GG>=0?g*CH+K1:(g+1)*CH);
  vector<u32> out;double tl=0;
  // 50 corner states at a time, to bound the memory
  // progress inside the chunk is kept in a local file, so that a stopped run goes on where it was
  char pn[32];snprintf(pn,32,"part%03d.tmp",g);if(GG>=0&&K0)snprintf(pn,32,"part%03d_%03d.tmp",g,K0);if(PP)snprintf(pn,32,"part%03d_%03dp%02d.tmp",g,K0,P0);int kk=g*CH+(GG>=0?K0:0);u64 pd=0;/* positions of the first state block that are done already */if(CH==1000)if(FILE*f=fopen(pn,"rb")){u64 h[5];if(fread(h,8,5,f)==5){out.resize(h[4]);if(fread(out.data(),4,h[4],f)==h[4])kk=h[0],tot=h[1],kept=h[2],pd=h[3],printf("chunk %d goes on at state %d, position %lu\n",g,kk,pd);else out.clear();}fclose(f);}
  auto save=[&](u64 k0,u64 t,u64 kp,u64 done){string q=string(pn)+"x";u64 h[5]={k0,t,kp,done,out.size()};FILE*f=fopen(q.c_str(),"wb");bool w=f&&fwrite(h,8,5,f)==5&&fwrite(out.data(),4,out.size(),f)==out.size();if(f)w&=!fclose(f);if(w)rename(q.c_str(),pn);};
  for(int k0=kk;k0<k1;k0+=50){if(k0>kk&&CH==1000&&!bad)save(k0,tot,kept,0);const u64 tot0=tot,kept0=kept;vector<vector<St>> PS(50),PI(50);
  int k2=min(k1,k0+50);AS.clear();AI.clear();AT.clear();double tb=omp_get_wtime();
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
  tl+=omp_get_wtime()-tb;vector<u8> ok(AS.size(),0);
  const double SV=getenv("SV")?atof(getenv("SV")):60;const u64 SEG=getenv("SEG")?atol(getenv("SEG")):65536;double ls=omp_get_wtime();
  const u64 E0=AS.size()*P0/100,E1=AS.size()*P1/100;for(u64 s0=max(E0,k0==kk?pd:0);s0<E1;s0+=SEG){u64 s1=min<u64>(E1,s0+SEG);
  #pragma omp parallel
  {Bt bt;
   #pragma omp for schedule(dynamic,1)
   for(size_t b=s0;b<s1;b+=256)bt.solve(&AS[b],&AI[b],min<size_t>(256,s1-b),&ok[b]);}
  // 12 bytes per position left: number of the corner class, then edge places (4 bits each) and flips
  for(size_t k=s0;k<s1;k++)if(!ok[k]){u64 w=0;for(int e=0;e<12;e++)w|=(u64)(AS[k].e[e]*2+AS[k].eo[e])<<(5*e);out.push_back(AT[k]);out.push_back((u32)w);out.push_back(w>>32);}
  if(s1<E1&&CH==1000&&!bad&&omp_get_wtime()-ls>SV){ls=omp_get_wtime();save(k0,tot0,kept0,s1);printf(" chunk %d state %d: %lu of %zu positions, %.0fs\n",g,k0,s1,AS.size(),ls-t);}}}
  if(bad){printf("recheck failed %lu\n",bad);return 1;}
  string tmp=fn+".part"+to_string(sh);FILE*f=fopen(tmp.c_str(),"wb");if(!f||fwrite(out.data(),4,out.size(),f)!=out.size()||fclose(f)||rename(tmp.c_str(),fn.c_str())){perror("write");return 2;}
  last=omp_get_wtime()-t;if(GG>=0)printf("PIECE %d to %d, %d to %d percent ",K0,K1,P0,P1);printf("CHUNK %d positions %lu kept %lu left %zu list %.0fs all %.0fs\n",g,tot,kept,out.size()/3,tl,last);unlink(pn);}
 puts("no chunk left");}
