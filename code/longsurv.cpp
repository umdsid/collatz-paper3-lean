// List of the long integer survivors of the coefficient stopping time.
// For every odd n < 2^(LOG2M+1) computes sigma_c(n) = min{ j>=1 : 2^{K_j} > 3^j } (as in sieve.cpp)
// and prints those n with sigma_c(n) > R0, i.e. the integers whose first R0 valuations lie in Omega_R0.
// Output (CSV on stdout):  n,sigma_c      (sigma_c = JMAX+1 means: survived to the cap)
// Build: g++ -O3 -std=c++17 -pthread -o longsurv longsurv.cpp      Usage: ./longsurv LOG2M R0 > list.csv
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <utility>
#include "bj.h"
typedef unsigned __int128 u128;
int main(int argc,char**argv){
  int lg = argc>1? atoi(argv[1]) : 24;
  int r0 = argc>2? atoi(argv[2]) : 100;
  if(r0<1 || r0>=JMAX){ fprintf(stderr,"R0 must be in 1..%d\n",JMAX-1); return 1; }
  uint64_t M = 1ULL<<lg;
  unsigned nt = std::thread::hardware_concurrency(); if(nt==0) nt=1;
  std::vector<std::vector<std::pair<uint64_t,int>>> found(nt);
  const uint64_t CH = 1ULL<<16;
  std::atomic<uint64_t> next(0);
  auto work = [&](unsigned t){
    auto &F = found[t];
    for(;;){
      uint64_t lo0 = next.fetch_add(CH);
      if(lo0 >= M) break;
      uint64_t hi0 = lo0+CH < M ? lo0+CH : M;
      for(uint64_t i=lo0;i<hi0;i++){
        uint64_t n = 2*i+1;
        u128 x = (u128)n; int K=0, sg=-1;
        for(int j=1;j<=JMAX;j++){
          x = 3*x+1;
          uint64_t lo=(uint64_t)x; int a;
          if(lo){ a=__builtin_ctzll(lo);} else { a=64; u128 y=x>>64; while(!(y&1)){a++;y>>=1;} }
          x >>= a; K+=a;
          if(K>=BJ[j]){ sg=j; break; }
        }
        if(sg<0) sg=JMAX+1;
        if(sg>r0) F.emplace_back(n,sg);
      }
    }
  };
  std::vector<std::thread> pool;
  for(unsigned t=0;t<nt;t++) pool.emplace_back(work,t);
  for(auto&th:pool) th.join();
  std::vector<std::pair<uint64_t,int>> all;
  for(auto&F:found) all.insert(all.end(),F.begin(),F.end());
  std::sort(all.begin(),all.end());
  printf("n,sigma_c\n");
  for(auto&p:all) printf("%llu,%d\n",(unsigned long long)p.first,p.second);
  fprintf(stderr,"longsurv: %zu integers with sigma_c > %d among the odd n < 2^%d\n",all.size(),r0,lg+1);
  return 0;
}
