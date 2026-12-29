// turn sequences for the blocks proved one by one (logs/atm-single.log): "id -1 n ax a b ..."
#include "coset.h"
int main(){initcube();initc4();inittab();initmetric(2);ifstream f("logs/atm-single.log");string l;ofstream o("singlewords.txt");
 auto dist=[](u64 k){int fs=k/2187,s=fss[fs];return (int)(ET[(u64)fsc[fs]*2187+tws[s][k%2187]].w[2]>>26);};
 while(getline(f,l)){if(l.find("full within")==string::npos)continue;u64 k=stoull(l);o<<k<<" -1 ";vector<int> w;while(dist(k)){int t=k%2187,ff=k/2187%2048,s=k/2187/2048,d=dist(k);for(int m=0;m<45;m++){u64 q=co(TT[m][t],FT[m][ff],ST[m][s]);if(dist(q)<d){w.push_back(m);k=q;break;}}}
  o<<w.size();for(int j=w.size()-1;j>=0;j--){auto&g=AX[w[j]];o<<" "<<g.ax<<" "<<((4-g.a)&3)<<" "<<((4-g.b)&3);}o<<"\n";}}
