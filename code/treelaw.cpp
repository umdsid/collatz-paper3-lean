// Exact offspring law and tree-size law of the 3-adic covering of Z_3 by primitive survivor words.
//  Omega_s = words (a_1..a_s) with 2^{K_j} < 3^j for all j <= s.   A word is primitive if no proper suffix lies in Omega.
//  A primitive word w gives the ball B(w) = { x in Z_3 : x = C(w) 2^{-K} mod 3^s }, and the predecessor of x along w is
//  (2^K x - C(w))/3^s.  K(x) = number of primitive balls containing x is the offspring number; T(x) = 1 + sum T(predecessors).
// Build: g++ -O3 -std=c++17 -o treelaw treelaw.cpp        Usage: ./treelaw S NSAMP_OFFSPRING NSAMP_TREES [seed]   (S <= 20)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <random>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef uint32_t u32;
static int S;
static u64 P3[64]; static int KMAX[64];
static u64 INV2[22][70];
struct Ball { u32 key; u32 K; u64 C; };
static std::vector<Ball> balls[22];
static int A[64]; static int KK[64];
static double primWeight[22]; static u64 primCount[22], omegaCount[22];

static void dfs(int s, u64 C){            // word of length s already in A[1..s], KK[0..s], C = C(w)
  if(s>=1){
    omegaCount[s]++;
    bool prim = true;
    for(int j=1;j<s && prim;j++){
      bool ok = true;
      for(int i=j+1;i<=s;i++){ if(KK[i]-KK[j] > KMAX[i-j]){ ok=false; break; } }
      if(ok) prim=false;
    }
    if(prim){
      primCount[s]++;
      u64 c0 = C % P3[s];
      u32 key = (u32)((c0 * INV2[s][KK[s]]) % P3[s]);
      balls[s].push_back(Ball{key,(u32)KK[s],C});
    }
  }
  if(s==S) return;
  int Kprev = KK[s];
  for(int a=1; Kprev+a <= KMAX[s+1]; a++){
    A[s+1]=a; KK[s+1]=Kprev+a;
    u64 Cn = 3*C + (1ULL<<Kprev);
    dfs(s+1,Cn);
  }
}
static u128 P3T[80];
static int TT = 60;
static long long capSize = 200000;
static long long truncated = 0;
static std::vector<std::pair<std::vector<Ball>::iterator,std::vector<Ball>::iterator>> dummy;

static inline std::pair<size_t,size_t> findRange(int s, u32 key){
  auto &v = balls[s];
  size_t lo = std::lower_bound(v.begin(), v.end(), key, [](const Ball&b, u32 k){return b.key<k;}) - v.begin();
  size_t hi = lo;
  while(hi<v.size() && v[hi].key==key) hi++;
  return {lo,hi};
}
static long long treeSize(u128 x, int t, long long &budget){
  long long size = 1;
  int smax = std::min(S,t);
  if(t < S) truncated++;
  for(int s=1;s<=smax;s++){
    u32 key = (u32)(x % (u128)P3[s]);
    auto rg = findRange(s,key);
    for(size_t i=rg.first;i<rg.second;i++){
      if(--budget < 0) return size;
      const Ball &b = balls[s][i];
      u128 v = ((u128)1<<b.K) * x % P3T[t];
      u128 c = (u128)b.C % P3T[t];
      u128 z = (v + P3T[t] - c) % P3T[t];
      u128 y = z / (u128)P3[s];
      size += treeSize(y, t-s, budget);
    }
  }
  return size;
}
int main(int argc,char**argv){
  S = argc>1? atoi(argv[1]) : 20; if(S>20) S=20;
  long long nOff = argc>2? atoll(argv[2]) : 2000000;
  long long nTree = argc>3? atoll(argv[3]) : 200000;
  u64 seed = argc>4? atoll(argv[4]) : 1;
  P3[0]=1; for(int i=1;i<64;i++) P3[i]=P3[i-1]*3;
  P3T[0]=1; for(int i=1;i<=TT;i++) P3T[i]=P3T[i-1]*3;
  for(int j=1;j<=S+1;j++){ int K=0; while(((u64)1<<(K+1)) < P3[j]) K++; KMAX[j]=K; }
  for(int s=1;s<=S;s++){
    u64 inv2 = (P3[s]+1)/2; INV2[s][0]=1%P3[s];
    for(int k=1;k<70;k++) INV2[s][k] = (u64)(((u128)INV2[s][k-1]*inv2) % P3[s]);
  }
  KK[0]=0;
  dfs(0,0);
  double G=0, m=0;
  fprintf(stderr,"depth   |Omega_s|    |Prim_s|    3^-s|Omega_s|   3^-s|Prim_s|\n");
  for(int s=1;s<=S;s++){
    double w1 = (double)omegaCount[s]/(double)P3[s], w2=(double)primCount[s]/(double)P3[s];
    G+=w1; m+=w2;
    if(s<=6 || s%5==0) fprintf(stderr,"%3d  %12llu %12llu   %.6f   %.6f\n",s,(unsigned long long)omegaCount[s],(unsigned long long)primCount[s],w1,w2);
  }
  fprintf(stderr,"sum_{s<=%d} 3^-s|Omega_s| = %.5f ; sum 3^-s|Prim_s| = %.5f ; Pi(1/3) truncated\n",S,G,m);
  for(int s=1;s<=S;s++) std::sort(balls[s].begin(),balls[s].end(),[](const Ball&a,const Ball&b){return a.key<b.key;});
  std::mt19937_64 rng(seed);
  // one-generation offspring law, by class of x mod 3
  std::vector<long long> cnt(40,0), cntc[3]; for(int c=0;c<3;c++) cntc[c].assign(40,0);
  long long ncl[3]={0,0,0}; double sum=0,sum2=0;
  for(long long it=0;it<nOff;it++){
    u64 r = rng() % P3[S];
    int k=0;
    for(int s=1;s<=S;s++){ auto rg=findRange(s,(u32)(r%P3[s])); k += (int)(rg.second-rg.first); }
    cnt[std::min(k,39)]++; int c=(int)(r%3); cntc[c][std::min(k,39)]++; ncl[c]++; sum+=k; sum2+=(double)k*k;
  }
  double mean=sum/nOff, var=sum2/nOff-mean*mean;
  printf("OFFSPRING (depth <= %d, %lld samples): mean %.4f variance %.4f\n",S,nOff,mean,var);
  for(int k=0;k<6;k++) printf("  P(K=%d) = %.4f\n",k,(double)cnt[k]/nOff);
  for(int c=0;c<3;c++){ double mc=0; for(int k=0;k<40;k++) mc+=k*(double)cntc[c][k]; printf("  class x=%d mod 3: share %.4f mean %.4f  P(K=0) %.4f\n",c,(double)ncl[c]/nOff,mc/ncl[c],(double)cntc[c][0]/ncl[c]); }
  // tree sizes
  std::vector<long long> hist(1,0); long long capped=0; double tsum=0; long long maxs=0;
  std::vector<long long> sizes;
  for(long long it=0;it<nTree;it++){
    u128 x = (((u128)rng())<<64 | rng()) % P3T[TT];
    long long budget = capSize;
    long long sz = treeSize(x,TT,budget);
    if(budget<0) capped++;
    sizes.push_back(sz); tsum+=sz; if(sz>maxs) maxs=sz;
  }
  printf("TREES (%lld roots, truncation events %lld, capped %lld): mean size %.4f, largest %lld\n",nTree,truncated,capped,tsum/nTree,maxs);
  int ks[]={1,2,3,4,5,6,7,8,9,10};
  for(int k: ks){ long long c=0; for(auto z:sizes) if(z==k) c++; printf("  P(size=%d) = %.4f\n",k,(double)c/nTree); }
  long long c11=0; for(auto z:sizes) if(z>=11) c11++; printf("  P(size>=11) = %.4f\n",(double)c11/nTree);
  return 0;
}
