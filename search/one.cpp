// ./one list.txt log W : for each block in the list, proves that all its 19,508,428,800 positions are within 19 ATM turns.
#include "cl3w.h"
int main(int c,char**v){initcube();initc4();inittab();initidx();initmetric(2);RED=true;inith();initorb();initcomp(4);mA=big<u8>(NB);mB=big<u8>(NB);mU=big<u8>(NB);ifstream f(v[1]);u64 k;set<u64> done;{ifstream g(v[2]);string l;while(getline(g,l))if(l.find("full")!=string::npos)done.insert(stoull(l));}
  while(f>>k){if(done.count(k))continue;CB x=rep(k);int d=ET[(u64)fsc[k/2187]*2187+tws[fss[k/2187]][k%2187]].w[2]>>26;double t=omp_get_wtime();u64 left=1;int W=max(d,atoi(v[3])),n=W;string s;
    for(;left&&W<=13;W++){phase({x},4,W,mB,mU);merge4(mB,mU,mA,true);for(n=W+1;n<=19&&left;n++){left=NB*8-expandA(mA,mB);swap(mA,mB);s+=" "+to_string(n)+":"+to_string(left);}if(!left)break;}
    ofstream(v[2],ios::app)<<k<<" distance "<<d<<" words "<<W<<s<<(left?" OPEN":" full within "+to_string(n-1))<<" "<<omp_get_wtime()-t<<"s\n";}}
