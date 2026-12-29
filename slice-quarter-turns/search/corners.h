// One corner state per class under the 48 symmetries and inversion.
#pragma once
static u8 CQ[48][8],CV[48][8][24];static vector<u32> CREP;static u8 EI[48][12],EV[48][12][24]; // image edge q comes from piece EI[g][q]; its value is EV[g][q][value of that piece]
static u32 cidx(const u8*v){u8 c[8];int o[8];for(int i=0;i<8;i++){c[i]=v[i]/3;o[c[i]]=v[i]%3;}int t=0;for(int i=0;i<7;i++)t=t*3+o[i];u64 q;memcpy(&q,c,8);return rk8(q)*2187+t;}
static void cstate(u32 k,u8*v){int t=k%2187;int o[8],q=0;for(int i=6;i>=0;i--){o[i]=t%3;q+=o[i];t/=3;}o[7]=(3-q%3)%3;for(int i=0;i<8;i++)v[i]=PC[k/2187][i]*3+o[PC[k/2187][i]];}
static void corners(){for(int g=0;g<48;g++)for(int p=0;p<8;p++)for(int w=0;w<24;w++){CB x=idc();swap(x.c[p],x.c[w/3]);x.co[p]=w%3;CB y=conj(conj3(x,g/16),g%16);CB one=conj(conj3(idc(),g/16),g%16);(void)one;
    // image piece: where piece p goes under the symmetry, read off from a state that twists p alone
    CB z=idc();z.co[p]=1;CB zz=conj(conj3(z,g/16),g%16);int q=-1;for(int i=0;i<8;i++)if(zz.co[i]){if(q>=0)abort();q=i;}CQ[g][p]=q;CV[g][p][w]=y.c[q]*3+y.co[q];}
  for(int g=0;g<48;g++)for(int p=0;p<12;p++){CB z=idc();z.eo[p]=1;CB zz=conj(conj3(z,g/16),g%16);int q=-1;for(int i=0;i<12;i++)if(zz.eo[i]){if(q>=0)abort();q=i;}EI[g][q]=p;for(int w=0;w<24;w++){CB x=idc();swap(x.e[p],x.e[w/2]);x.eo[p]=w%2;CB y=conj(conj3(x,g/16),g%16);EV[g][q][w]=y.e[q]*2+y.eo[q];}}
  {mt19937_64 r(5);for(int i=0;i<20000;i++){CB x=idc();for(int j=0;j<25;j++)x=mulc(x,AX[r()%45].m);int g=r()%48;CB y=conj(conj3(x,g/16),g%16);for(int q=0;q<12;q++){int p=EI[g][q];if(EV[g][q][x.e[p]*2+x.eo[p]]!=y.e[q]*2+y.eo[q]){puts("edge symmetry table wrong");abort();}}}}
  const u32 N=40320u*2187;vector<u64> seen(N/64+1,0);u64 sum=0;for(u32 k=0;k<N;k++)if(!(seen[k>>6]>>(k&63)&1)){CREP.push_back(k);u8 v[8],w[8],z[8];cstate(k,v);if(cidx(v)!=k)abort();for(int i=0;i<8;i++){int c=v[i]/3;w[c]=i*3+(3-v[i]%3)%3;}
      for(int inv=0;inv<2;inv++)for(int g=0;g<48;g++){const u8*a=inv?w:v;for(int i=0;i<8;i++)z[CQ[g][i]]=CV[g][i][a[i]];u32 m=cidx(z);u64&s=seen[m>>6];if(!(s>>(m&63)&1)){s|=1ull<<(m&63);sum++;}}}
  printf("corner classes %zu, states covered %lu of %u\n",CREP.size(),sum,N);if(sum!=N)abort();}
