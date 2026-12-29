// For every plan line write a turn sequence whose result lies in the chosen coset: "index axis n  ax a b  ax a b ..."
#include "coset.h"
int main(){initcube();initc4();inittab();initmetric(2);ifstream f("plan.txt");u64 id;int ax,i=0;FILE*o=fopen("planwords.txt","w");
 auto dist=[](u64 k){int fs=k/2187,s=fss[fs];return (int)(ET[(u64)fsc[fs]*2187+tws[s][k%2187]].w[2]>>26);};
 while(f>>id>>ax){CB x=rep(id);vector<int> w;u64 k=coord(x);while(dist(k)){int t=k%2187,ff=k/2187%2048,s=k/2187/2048,d=dist(k);for(int m=0;m<45;m++){u64 q=co(TT[m][t],FT[m][ff],ST[m][s]);if(dist(q)<d){w.push_back(m);k=q;break;}}}
  fprintf(o,"%d %d %zu",i++,ax,w.size());for(int j=w.size()-1;j>=0;j--){auto&g=AX[w[j]];fprintf(o," %d %d %d",g.ax,(4-g.a)&3,(4-g.b)&3);}fprintf(o,"\n");}fclose(o);printf("%d\n",i);}
