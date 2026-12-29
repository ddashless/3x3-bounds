// Leftover check. usage: fix plan gdir out SHARE NSHARES [test]
// S = the leftover positions of the hubs. A position q with a covered view is fine if the walk from some covered view ends outside S.
// Otherwise every covered view of q ends in S, so q = p*u for some p in S and some u in U(hub), the set of walks that end there. All these p*u are tried, and the ones not fine are written to out.
#include "par.h"
static const u64 MAGIC=0x5351544d32315634ull;
static vector<vector<u64>> LF;static void readgroups(const string&dir){LF.resize(PLAN.size());u64 n=0;int miss=0;for(size_t g=0;g<PLAN.size();g++){char b[32];snprintf(b,32,"/g%04zu.bin",g);FILE*f=fopen((dir+b).c_str(),"rb");if(!f){miss++;continue;}u64 h[5];if(fread(h,8,5,f)!=5||h[0]!=MAGIC||h[1]!=g||h[2]!=PLAN[g].first||h[3]!=(u64)PLAN[g].second){printf("bad file %zu\n",g);exit(1);}LF[g].resize(h[4]);u64 z;if(fread(LF[g].data(),8,h[4],f)!=h[4]||fread(&z,1,1,f)==1){printf("bad size %zu\n",g);exit(1);}fclose(f);n+=h[4];}printf("groups read, %d missing, leftovers %lu\n",miss,n);if(miss&&!getenv("PARTIAL"))exit(1);}
static bool fine(const St&F,const St&I,int d0){for(int d=d0;d<6;d++){const St&s=d>=3?I:F;u32 fs,t;coordc(s,d%3,fs,t);int q;if(PAR[eidx(fs,t,q)]==OPEN)continue;__m256i P=conjp(s,d%3);Ch c=chase(fs,t,&P);if(!hshas(keyp(P,c.e)))return true;}return false;}
// Batch form of fine() from view 1 on, with prefetching. Positions p*WE[id]; ok[i]=0 for the ones not fine.
static vector<__m256i> WC,WOq;static void initwv(){WC.resize(WE.size());WOq.resize(WE.size());for(size_t i=0;i<WE.size();i++){WC[i]=permv(WE[i]);u8 b[32]={};for(int k=0;k<12;k++)b[k]=WE[i].eo[k];for(int k=0;k<8;k++)b[16+k]=WE[i].co[k];WOq[i]=_mm256_loadu_si256((__m256i*)b);}}
struct Bf{static const int B=128;St F[B];struct W{__m256i P;u32 fs,t,e;u64 k;u8 s,n;}w[B];int id[B];
 static St inv(const St&f){St r;for(int k=0;k<16;k++){r.e[k]=k;r.c[k]=k;r.eo[k]=r.co[k]=0;}for(int k=0;k<12;k++){r.e[f.e[k]]=k;r.eo[f.e[k]]=f.eo[k];}for(int k=0;k<8;k++){r.c[f.c[k]]=k;r.co[f.c[k]]=f.co[k]?3-f.co[k]:0;}return r;}
 template<class G>void go(const CB&p,const u32*u,int n,G bad){__m256i pp=permv(p);u8 b[32]={};for(int k=0;k<12;k++)b[k]=p.eo[k];for(int k=0;k<8;k++)b[16+k]=p.co[k];__m256i po=_mm256_loadu_si256((__m256i*)b);const __m256i three=_mm256_set1_epi8(3),e1=_mm256_set_m128i(_mm_setzero_si128(),_mm_set1_epi8(1));
   int k=n;for(int i=0;i<n;i++){__m256i q=_mm256_shuffle_epi8(WC[u[i]],pp),o=_mm256_shuffle_epi8(WOq[u[i]],pp);__m256i a=_mm256_add_epi8(o,po);__m256i x=_mm256_and_si256(_mm256_xor_si256(o,po),e1),y=_mm256_min_epu8(a,_mm256_sub_epi8(a,three));o=_mm256_blend_epi32(y,x,15);
     _mm_storeu_si128((__m128i*)F[i].e,_mm256_castsi256_si128(q));_mm_storeu_si128((__m128i*)F[i].c,_mm256_extracti128_si256(q,1));_mm_storeu_si128((__m128i*)F[i].eo,_mm256_castsi256_si128(o));_mm_storeu_si128((__m128i*)F[i].co,_mm256_extracti128_si256(o,1));id[i]=i;}
   for(int d=1;d<6&&k;d++){if(d==3)for(int q=0;q<k;q++)F[id[q]]=inv(F[id[q]]); // from here on F holds the inverse
     int c=0,cid[B],kk=0,ho[B],hn=0;for(int q=0;q<k;q++){W&x=w[id[q]];coordc(F[id[q]],d%3,x.fs,x.t);x.n=0;x.P=conjp(F[id[q]],d%3);cid[c++]=id[q];}
     while(c){for(int q=0;q<c;q++){W&x=w[cid[q]];int s;x.e=eidx(x.fs,x.t,s);x.s=s;_mm_prefetch((char*)&PAR[x.e],_MM_HINT_T0);}
       int z=0;for(int q=0;q<c;q++){W&x=w[cid[q]];u8 m=PAR[x.e];if(m==OPEN){if(x.n)abort();id[kk++]=cid[q];continue;}if(m==HUBC){__m256i P=_mm256_shuffle_epi8(SG[x.s],_mm256_shuffle_epi8(x.P,SGI[x.s]));x.k=keyp(P,x.e);_mm_prefetch((char*)&SPH[x.k>>20&HSM],_MM_HINT_T0);ho[hn++]=cid[q];continue;}if(x.n==4)abort();x.n++;int j=minv[x.s][m];stepc(x.fs,x.t,j);x.P=_mm256_shuffle_epi8(MP[j],x.P);cid[z++]=cid[q];}
       c=z;}
     for(int q=0;q<hn;q++)if(hshas(w[ho[q]].k))id[kk++]=ho[q];k=kk;}
   for(int q=0;q<k;q++)bad(u[id[q]]);}};
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);initcube();initc4();inittab();initidx();initmetric(1);inith();initrk();initnxl();initpos();double T0=omp_get_wtime();initpar(v[1]);initwords();initwv();u64 op=opencount(nullptr);printf("open cosets %lu = %.5f  %.0fs\n",op,(double)op/NCO,omp_get_wtime()-T0);readgroups(v[2]);int sh=atoi(v[4]),ns=atoi(v[5]);bool test=c>6;
 vector<pair<u32,Own>> O(OWN.begin(),OWN.end());sort(O.begin(),O.end(),[](auto&a,auto&b){return a.first<b.first;});unordered_map<u32,int> OI;for(size_t i=0;i<O.size();i++)OI[O[i].first]=i;
 mt19937_64 rr(99);vector<CB> TQ; // test: random positions whose hub positions, for all covered views, are put into S by hand
 if(test)for(int i=0;i<3000;i++){CB q=idc();for(int k=0;k<60;k++)q=mulc(q,AX[rr()%45].m);int any=0;St F=mkst0(q),I=mkst0(invc(q));for(int d=0;d<6;d++){const St&s=d>=3?I:F;u32 fs,t;coordc(s,d%3,fs,t);int z;if(PAR[eidx(fs,t,z)]==OPEN)continue;any=1;__m256i P=conjp(s,d%3);Ch ch=chase(fs,t,&P);Own w=OWN.at(ch.e);
      // P is the permutation of p^s for p = h^-1 x a_j: recover h
      CB y=rep(PLAN[w.g].first);if(w.j)y=mulc(y,AX[PLAN[w.g].second*15+w.j-1].m);__m256i R=_mm256_shuffle_epi8(SGI[w.s],_mm256_shuffle_epi8(P,SG[w.s]));u8 b[32];_mm256_storeu_si256((__m256i*)b,R);CB p=y;for(int k=0;k<12;k++)p.e[k]=b[k];for(int k=0;k<8;k++)p.c[k]=b[16+k];
      u8 hb[32];for(int k=0;k<32;k++)hb[k]=k&15;CB yi=invc(y),pi=invc(p);for(int k=0;k<12;k++)hb[k]=pi.e[y.e[k]];for(int k=0;k<8;k++)hb[16+k]=pi.c[y.c[k]];for(int k=0;k<8;k++)if(hb[k]>7){puts("not in H");return 1;}
      u64 h=leafidx(_mm256_loadu_si256((__m256i*)hb)); // y*p^-1
      LF[w.g].push_back((u64)w.j<<40|h);}
    if(any)TQ.push_back(q);}
 u64 tot=0;for(auto&l:LF)tot+=l.size();hsinit(tot*2+1024);vector<vector<vector<u64>>> BY(PLAN.size(),vector<vector<u64>>(16));for(size_t g=0;g<PLAN.size();g++)for(u64 k:LF[g])BY[g][k>>40].push_back(k&((1ull<<40)-1));LF.clear();
 vector<vector<CB>> L(O.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(size_t i=0;i<O.size();i++){auto&w=O[i].second;bool mine=test||(int)(w.g%ns)==sh;for(u64 h:BY[w.g][w.j]){CB p=conj(leftpos(w.g,w.j,h),w.s);if(coord(p)!=(u64)REPS[O[i].first/2187]*2187+O[i].first%2187)abort();hsput(keyp(permv(p),O[i].first));if(mine)L[i].push_back(p);}}
 printf("leftover table ready %.0fs\n",omp_get_wtime()-T0);
 u64 WB=(WE.size()+63)/64;vector<u64> U(O.size()*WB,0);
 static u32 HT1[65536],HT2[65536];memset(HT2,255,sizeof HT2);for(size_t i=0;i<O.size();i++){u32 h=O[i].first*2654435761u>>16;while(HT2[h]!=~0u)h=(h+1)&65535;HT1[h]=O[i].first;HT2[h]=i;}
 static u8 CI[16][18];for(int s=0;s<16;s++)for(int j=0;j<NG;j++){int z=0;while(minv[s][z]!=INVG[j])z++;CI[s][j]=z;}
 #pragma omp parallel for schedule(dynamic,64)
 for(u32 f0=0;f0<495*2048;f0++){struct W{u32 fs,t,e;u8 s,n,mv[4];};W w[2187];int id[2187],k=2187;for(int t=0;t<2187;t++)w[t]=W{f0,(u32)t,0,0,0},id[t]=t; // same walk as chase(), a row at a time
   while(k){for(int q=0;q<k;q++){W&x=w[id[q]];int s;x.e=eidx(x.fs,x.t,s);x.s=s;_mm_prefetch((char*)&PAR[x.e],_MM_HINT_T0);}
     int kk=0;for(int q=0;q<k;q++){W&x=w[id[q]];u8 m=PAR[x.e];if(m==OPEN){if(x.n)abort();continue;}if(m==HUBC){u32 g=0;for(int i=x.n-1;i>=0;i--)g=WN[g][CI[x.s][x.mv[i]]];u32 h=x.e*2654435761u>>16;while(HT1[h]!=x.e){if(HT2[h]==~0u)abort();h=(h+1)&65535;}u64&y=U[HT2[h]*WB+(g>>6)],b=1ull<<(g&63);if(!(__atomic_load_n(&y,__ATOMIC_RELAXED)&b))__atomic_fetch_or(&y,b,__ATOMIC_RELAXED);continue;}
       if(x.n==4)abort();int j=minv[x.s][m];stepc(x.fs,x.t,j);x.mv[x.n++]=j;id[kk++]=id[q];_mm_prefetch((char*)&fsx[x.fs],_MM_HINT_T0);}
     k=kk;}}
 u64 us=0;for(u64 x:U)us+=__builtin_popcountll(x);printf("walks per hub class %.0f (sum %lu)  %.0fs\n",(double)us/O.size(),us,omp_get_wtime()-T0);fflush(stdout);
 vector<St> out;u64 n=0,left=0;double t1=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic,1) reduction(+:n,left)
 for(size_t i=0;i<O.size();i++){if(L[i].empty())continue;vector<St> o;vector<u32> u;for(u64 w=0;w<WB;w++)for(u64 b=U[i*WB+w];b;b&=b-1)u.push_back(w*64+__builtin_ctzll(b));auto B=make_unique<Bf>();for(auto&p:L[i]){left++;n+=u.size();for(size_t z=0;z<u.size();z+=Bf::B)B->go(p,&u[z],min<size_t>(Bf::B,u.size()-z),[&](u32 g){CB q=mulc(p,WE[g]);St F=mkst0(q),I=mkst0(invc(q));if(fine(F,I,1)){puts("batch and single test differ");exit(1);}o.push_back(F);o.push_back(I);});}
   #pragma omp critical
   out.insert(out.end(),o.begin(),o.end());}
 double e=omp_get_wtime()-t1;FILE*f=fopen(v[3],"wb");if(!f||fwrite(out.data(),sizeof(St),out.size(),f)!=out.size()||fclose(f)){perror("out");return 1;}
 printf("share %d of %d: leftovers %lu, tried %lu, not fine %zu, %.0fs (%.0f core-ns each)\nDONE\n",sh,ns,left,n,out.size()/2,e,e*4e9/max<u64>(n,1));
 if(test){auto can=[&](const CB&q){vector<u8> best;for(int inv=0;inv<2;inv++)for(int d=0;d<3;d++){CB z=conj3(inv?invc(q):q,d);for(int s=0;s<16;s++){CB y=conj(z,s);vector<u8> k;for(int i=0;i<8;i++)k.push_back(y.c[i]*3+y.co[i]);for(int i=0;i<12;i++)k.push_back(y.e[i]*2+y.eo[i]);if(best.empty()||k<best)best=k;}}return best;};
   set<vector<u8>> S;for(size_t i=0;i<out.size();i+=2){CB q;for(int k=0;k<8;k++)q.c[k]=out[i].c[k],q.co[k]=out[i].co[k];for(int k=0;k<12;k++)q.e[k]=out[i].e[k],q.eo[k]=out[i].eo[k];S.insert(can(q));}int hit=0;for(auto&q:TQ)hit+=S.count(can(q));printf("test: %zu planted positions, %d found\n",TQ.size(),hit);}}
