#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    char *end = NULL;
    if (argc!=2) return 2;
    errno=0;
    uint64_t X=strtoull(argv[1],&end,10);
    if(errno || *end || X<4 || X>1000000000ULL) return 2;
    uint16_t *spf=calloc((size_t)X,sizeof(*spf));
    if(!spf) return 3;
    for(uint64_t p=2;p*p<X;p++) if(!spf[p])
        for(uint64_t n=p*p;n<X;n+=p) if(!spf[n]) spf[n]=(uint16_t)p;
    puts("u,n,Omega");
    for(uint64_t u=4;u<X;u++) {
        uint64_t p=spf[u];
        if(!p) continue;
        for(uint64_t n=2,f=1;n<p;n++) {
            f=f*n%u;
            if(f!=u-1) continue;
            unsigned count=0; uint64_t v=u;
            while(spf[v]) {v/=spf[v]; count++;}
            printf("%" PRIu64 ",%" PRIu64 ",%u\n",u,n,count+1);
            break;
        }
    }
    free(spf);
    return ferror(stdout)!=0;
}
