// Exact finite part for the rational-alignment result on Erdos #677.
// Compile: g++ -O3 -std=c++17 verify_677_alignment.cpp -o align && ./align
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <cstdlib>
using namespace std;
constexpr int L=17051708, N=L+1000;
vector<int> big(N+1), spf(N+1);
long long windows=0, narrow=0, broad=0, tests=0, passed=0;
// q divides some integer in the block t+1,...,t+k.
inline bool hits(int q,int t,int k){return t/q != (t+k)/q;}
// Each primary factor of every term in s-block occurs in t-block.
bool divblock(int s,int t,int k){
    for(int j=1;j<=k;++j) {
        int z=s+j;
        while(z>1) {
            int p=spf[z], q=1;
            do {q*=p; z/=p;} while(z%p==0);
            if(!hits(q,t,k))return false;
        }
    }
    return true;
}
void test(int n,int m,int k){
    if(n<0 || n>m-k)return;
    ++tests;
    if(!hits(big[m+1],n,k) || !hits(big[m+k],n,k))return;
    ++passed;
    if(divblock(m,n,k) && divblock(n,m,k)){
        cout<<"Collision "<<n<<" "<<m<<" "<<k<<endl; exit(1);
    }
}
int main(){
    for(int p=2;p<=N;++p) if(!spf[p]){
        for(int z=p;z<=N;z+=p) if(!spf[z]) spf[z]=p;
        for(long long q=p;q<=N;q*=p)
            for(int z=int(q);z<=N;z+=int(q))big[z]=max(big[z],int(q));
    }
    int next=L;
    while(next<=N && spf[next]!=next)++next;
    if(next>N) return 2;
    cout<<"First bounding prime "<<next<<endl;
    int gap=0;
    for(int m=L-1;m>=3;--m){
        // next is the first prime strictly greater than m.
        int stop=min(m,next-m-1);
        gap=max(gap,stop);
        for(int k=3;k<=stop;++k){
            ++windows;
            if(m<100*k){
                ++broad;
                for(int n=0;n<=m-k;++n)test(n,m,k);
                continue;
            }
            int G=0, w=0;
            for(int y=m+1;y<=m+k;++y)if(big[y]>11*(k-1)){
                w=y; G=gcd(G,y);
                if(G==1)break;
            }
            if(G==1)continue;
            ++narrow;
            for(int a=2;a<=10;++a)if(G%a==0)
                for(int b=1;b<a && a+b<=11;++b)if(gcd(a,b)==1){
                    // If w is nonzero its pair must be exact. Otherwise
                    // try every y divisible by a as the exact-pair witness.
                    int lo=w?w:m+1,hi=w?w:m+k;
                    for(int y=lo;y<=hi;++y)if(y%a==0)
                        for(int i=1;i<=k;++i)test((y/a)*b-i,m,k);
                }
        }
        if(spf[m]==m) next=m;
    }
    cout<<"Max k "<<gap<<"; windows "<<windows<<"; broad "<<broad
        <<"; narrow survivors "<<narrow<<"; tests "<<tests
        <<"; passed initial filter "<<passed<<"; no collisions.\n";
}
