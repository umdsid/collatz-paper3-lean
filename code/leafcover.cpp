// 3-adic coverage of Z_3 by balls B(w) of words with 2^K<3^s (any intermediate heights) versus survivor words only.
// Build: g++ -O3 -std=c++17 -o leafcover leafcover.cpp   Usage: ./leafcover S   (S <= 15 is comfortable)
// Fraction of Z_3 (residues mod 3^S) lying in a ball B(w) of SOME word w (length s<=S) with 2^K < 3^s (final height > 0),
// versus only survivor words (all prefix heights > 0).  Class split by x mod 3.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
typedef uint64_t u64;
static int S; static u64 P3[32]; static int KMAX[40];
static u64 INV2pow(int s,int K){ // 2^{-K} mod 3^s : 2^{-1} = (3^s+1)/2
  u64 inv=(P3[s]+1)/2, r=1; for(int i=0;i<K;i++) r=(unsigned __int128)r*inv%P3[s]; return r; }
static std::vector<uint8_t> covAll, covSurv;
static void mark(std::vector<uint8_t>&v,int s,u64 xb){ for(u64 x=xb; x<P3[S]; x+=P3[s]) v[x]=1; }
static int A[40];
// enumerate words of length s (any intermediate), final K<=KMAX[s]; track survivor flag (all prefixes ok)
static void dfs(int j,int s,u64 C,int K,bool surv){
  if(j==s){
    u64 xb=(unsigned __int128)(C%P3[s])*INV2pow(s,K)%P3[s];
    mark(covAll,s,xb); if(surv) mark(covSurv,s,xb); return; }
  // remaining steps s-j each need a>=1: K + a + (s-j-1) <= KMAX[s]
  for(int a=1; K+a+(s-j-1)<=KMAX[s]; a++){
    u64 Cn=3*C+(1ULL<<K);
    bool sv = surv && (K+a<=KMAX[j+1]);
    dfs(j+1,s,Cn,K+a,sv);
  }
}
int main(int argc,char**argv){
  S=atoi(argv[1]); P3[0]=1; for(int i=1;i<32;i++) P3[i]=P3[i-1]*3;
  for(int j=1;j<40;j++){ int k=0; while((1.0L*(k+1))*0.6931471805599453L < j*1.0986122886681098L) k++; KMAX[j]=k; } // largest K with 2^K<3^j
  covAll.assign(P3[S],0); covSurv.assign(P3[S],0);
  for(int s=1;s<=S;s++){ dfs(0,s,0,0,true);
    u64 ca[3]={0,0,0}, cs[3]={0,0,0};
    for(u64 x=0;x<P3[S];x++){ ca[x%3]+=covAll[x]; cs[x%3]+=covSurv[x]; }
    double n3=P3[S]/3.0;
    printf("depth<=%2d  covered by some ball with 2^K<3^s: class1 %.4f class2 %.4f | survivor words only: class1 %.4f class2 %.4f | uncovered overall: all %.4f surv %.4f\n",
      s, ca[1]/n3, ca[2]/n3, cs[1]/n3, cs[2]/n3, 1-(ca[1]+ca[2])/(double)P3[S], 1-(cs[1]+cs[2])/(double)P3[S]);
    fflush(stdout);
  }
}
