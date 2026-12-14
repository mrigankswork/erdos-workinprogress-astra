#include <stdio.h>
#include <stdint.h>
int main(void) {
  unsigned p,k;
  while(scanf("%u %u",&p,&k)==2) {
    uint64_t r=1; unsigned hits=0, cuts[32];
    for(unsigned j=1;j<p;++j) {
      r=r*j%p;
      if(r==1) {
        cuts[hits++]=j;
        if(hits==k) {
          printf("%u cuts 0",p);
          for(unsigned i=0;i<hits;i++) printf(" %u",cuts[i]);
          puts(""); return 0;
        }
      }
    }
  }
}
