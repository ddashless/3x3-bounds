// ./run plan.txt shard shards log : solves plan lines i with i%shards==shard, one log line each; lines already in the log are skipped.
#include "cl3.h"
int main(int c,char**v){vector<pair<u64,int>> P;{ifstream f(v[1]);u64 a;int b;while(f>>a>>b)P.push_back({a,b});}int S=atoi(v[2]),N=atoi(v[3]);double T=c>5?atof(v[5]):1e18;set<int> done;auto rd=[&]{for(string fn:{string(v[4]),string("logs/atm-")+v[2]+".log",string("logs/atm-first.log")}){ifstream f(fn);string l;while(getline(f,l)){int i;if(sscanf(l.c_str(),"%d ok",&i)==1&&l.find(" ok ")!=string::npos)done.insert(i);}}};rd();
  initcube();initc4();inittab();initidx();initmetric(2);initclq();double t0=omp_get_wtime();
  int top=c>6?atoi(v[6]):((int)P.size()-1-S)/N*N+S;for(int i=top;i>=S&&omp_get_wtime()-t0<T;i-=N)if(rd(),!done.count(i)){CB x=rep(P[i].first);int d=(ET[(u64)fsc[sl(x)*2048+fl(x)]*2187+tws[fss[sl(x)*2048+fl(x)]][tw(x)]].w[2]>>26);string s;u64 q=1;int K=3;
    for(;q&&K<=15;K+=2){s+=" K"+to_string(K)+" ";q=clq(x,P[i].second,K,s,K<9?2500:~0ull);}
    ofstream(v[4],ios::app)<<i<<(q?" FAIL ":" ok ")<<P[i].first<<" "<<P[i].second<<s<<"\n";}
}
