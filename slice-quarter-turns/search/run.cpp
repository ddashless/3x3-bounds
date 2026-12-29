// Work through a plan of groups. usage: run plan.txt SHARE NSHARES OUTDIR SECONDS
// For each group (x, axis): all 16 blocks x*a, every position within 21 turns except the ones listed in OUTDIR/gNNNN.bin.
// File: magic, plan line number, x, axis, count, then (member<<40 | index of h) for each position h^-1 x a that is left.
#include "hub.h"
static const u64 MAGIC=0x5351544d32315634ull;
int main(int c,char**v){if(c<6){puts("usage: run plan share nshares outdir seconds");return 1;}double T0=omp_get_wtime();int sh=atoi(v[2]),ns=atoi(v[3]);string od=v[4];double lim=atof(v[5]);
 vector<pair<u64,int>> P;{ifstream f(v[1]);u64 a;int b;while(f>>a>>b)P.push_back({a,b});}if(P.empty()){puts("empty plan");return 1;}
 auto fn=[&](int g){char b[32];snprintf(b,32,"/g%04d.bin",g);return od+b;};auto have=[&](int g){struct stat s;return stat(fn(g).c_str(),&s)==0;};
 initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();loadcomp(9,"comp9.bin");TGT=21;bA=big<u8>(NB);bB=big<u8>(NB);bC=big<u8>(NB);
 vector<int> Q;for(int g=sh;g<(int)P.size();g+=ns)Q.push_back(g);for(int k=1;k<ns;k++){int s=(sh+k)%ns;vector<int> o;for(int g=s;g<(int)P.size();g+=ns)o.push_back(g);Q.insert(Q.end(),o.rbegin(),o.rend());} // own share first, then the others from the end
 const int ORD[16]={0,5,10,15,2,8,7,13,1,3,4,6,9,11,12,14};double last=0;
 for(int g:Q){if(have(g))continue;double t=omp_get_wtime();if(t-T0+max(last,420.)*1.1>lim){puts("time limit");return 0;}
  CB x=rep(P[g].first);int ax=P[g].second;initclique(ax);BLOCK=blockcode(ax);memset(has17,0,sizeof has17);Hub H;int n17=0;bool strong=true;for(int i=0;i<16;i++){if(i>=10||(i>=7&&H.left()<9000))strong=false;/* more long searches while the blocks done so far still leave many */turn2(x,ORD[i],strong?17:16,H);n17+=strong;}
  vector<u64> o{MAGIC,(u64)g,P[g].first,(u64)ax,0};for(int j=0;j<16;j++){if(!H.st[j])abort();for(int p=0;p<SEG;p++)for(u32 q:H.L[j].v[p])o.push_back((u64)j<<40|(sg(p)*8+q));}o[4]=o.size()-5;
  string tmp=fn(g)+".part"+to_string(sh);FILE*f=fopen(tmp.c_str(),"wb");if(!f||fwrite(o.data(),8,o.size(),f)!=o.size()||fclose(f)){perror("write");return 2;}if(rename(tmp.c_str(),fn(g).c_str())){perror("rename");return 2;}
  last=omp_get_wtime()-t;fprintf(stdout,"DONE %d share %d left %lu in %.0fs, %d long\n",g,sh,o[4],last,n17);fflush(stdout);}
 puts("no group left");}
