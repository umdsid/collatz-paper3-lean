// Fraction of odd integers x in (2^k,2^(k+1)) with no smaller odd ancestor (leaves), by class mod 3.
// An ancestor n<x of x is found iff x occurs in the ascending part of the orbit of n (orbit points before it first falls below n).
// Build: g++ -O3 -std=c++17 -o leafcheck leafcheck.cpp   Usage: ./leafcheck L   (integers below 2^L; L=28 takes 3 s, memory 2^L bytes)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
typedef uint64_t u64;
int main(int argc,char**argv){
  int L=atoi(argv[1]); u64 N=1ULL<<L;
  std::vector<uint8_t> hasAnc(N,0);   // x has an odd ancestor n<x (ascending-part orbit points)
  for(u64 n=3;n<N;n+=2){
    u64 x=n;
    for(;;){ x=3*x+1; while(!(x&1)) x>>=1; if(x<n) break; if(x<N) hasAnc[x]=1; }
  }
  // odd x in (N/4, N/2], (N/2,N): fraction with no smaller ancestor, by class mod 3
  for(int lo=L-3; lo<L; lo++){
    u64 a=1ULL<<lo, b=1ULL<<(lo+1);
    u64 cnt[3]={0,0,0}, no[3]={0,0,0};
    for(u64 x=a+1;x<b;x+=2){ int c=x%3; cnt[c]++; if(!hasAnc[x]) no[c]++; }
    printf("odd x in (2^%d,2^%d): no smaller ancestor: class0 %.4f  class1 %.4f  class2 %.4f   overall %.4f\n",lo,lo+1,
      (double)no[0]/cnt[0],(double)no[1]/cnt[1],(double)no[2]/cnt[2],(double)(no[0]+no[1]+no[2])/(cnt[0]+cnt[1]+cnt[2]));
  }
}
