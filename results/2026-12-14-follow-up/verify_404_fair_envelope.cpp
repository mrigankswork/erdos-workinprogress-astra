// Independent audit: use forward row weights at x=-1009, not inverse factorials.
// Compile using: c++ -O3 -std=c++17 verify_404_fair_envelope.cpp -o verify404 && ./verify404
#include <array>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <iostream>
int main() {
  constexpr int p=1009,Q=p*p;
  std::array<uint64_t,p> b;
  b[0]=1;
  for (int i=1;i<p;++i) b[i]=b[i-1]*(Q+i-p)%Q;
  uint64_t best=UINT64_MAX,t0=0;
  for (uint64_t t=1;t<Q;++t) {
    uint64_t sum=0;
    for (auto w:b){
      uint64_t r=t*w%Q, h=std::min(r,Q-r);
      sum+=h*h;
      if (sum>=best) break;
    }
    if(sum<best) {best=sum;t0=t;}
  }
  std::cout<<"min="<<best<<" forward frequency="<<t0<<" lower threshold="<<73ULL*Q*Q<<std::endl;
  return (best==76510422292745ULL && best>73ULL*Q*Q)?0:1;
}
