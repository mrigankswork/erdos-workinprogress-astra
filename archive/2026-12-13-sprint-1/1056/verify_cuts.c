#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
int main(void) {
  unsigned p,k,b;
  while (scanf("%u%u",&p,&k)==2) {
    for (unsigned d=2; (uint64_t)d*d<=p; ++d) if(p%d==0) return 1;
    unsigned a=0;
    for(unsigned i=0;i<=k;i++) {
      if (scanf("%u",&b)!=1 || b>=p || (i==0?b!=0:b<=a)) return 2;
      if(i) {
        uint64_t r=1;
        for(unsigned j=a+1; j<=b; ++j) r=r*j%p;
        if(r!=1) return 3;
      }
      a=b;
    }
    printf("k=%u p=%u: prime and each individual interval product verified\n",k,p);
  }
}
