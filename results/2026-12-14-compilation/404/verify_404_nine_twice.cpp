// Exact two disjoint row alphabets through 9 at p=1009.
// Build: g++ -std=c++17 -O3 verify_404_nine_twice.cpp -o verify_404_nine_twice
#include <array>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdint>
using namespace std;
using Z=unsigned __int128;
constexpr int p=1009,B=p*p;
Z pw[13],w[p];
vector<int> spare;
int cursor;
using List=vector<Z>;
// For a node of depth d, assigned c disjoint coefficients,
// output all subset sums accepted by the tree modulo p^g,
// divided by the imposed factor p^(2d-1) (or 1 for d=0).
List node(int d,int c,int g) {
    if(d==0) {
        assert(c>0 && c<=18);
        List a(1,0);
        a.reserve(1<<c);
        for(int i=0;i<c;i++) {
            Z b=w[spare.at(cursor++)]%pw[g];
            int m=a.size();
            for(int x=0;x<m;x++){
                Z v=a[x]+b;
                a.push_back(v>=pw[g]?v-pw[g]:v);
            }
        }
        return a;
    }
    List a=node(d-1,c/2,g), b=node(d-1,c-c/2,g);
    int Q=(d==1?p:B);
    int e=g-2*d+1;
    assert(e>=2);
    Z R=pw[e];
    vector<int> head(Q,-1),next(a.size());
    for(int i=0;i<(int)a.size();i++) {
        int k=a[i]%Q; a[i]/=Q;
        next[i]=head[k];head[k]=i;
    }
    List out;
    bool last=(e==2);
    vector<unsigned char> seen(last?B:0);
    if(!last) out.reserve(a.size()*b.size()/Q*11/10);
    for(Z t:b) {
        int k=t%Q;
        Z hi=t/Q+(k!=0);
        for(int i=head[k==0?0:Q-k];i>=0;i=next[i]) {
            Z val=a[i]+hi;
            if(val>=R) val-=R;
            if(last) seen[(size_t)val]=1;
            else out.push_back(val);
        }
    }
    if(last) {
        int z=count(seen.begin(),seen.end(),0);
        printf("depth %d: p^%d through p^%d: %d missing of %d\n",d,g-2,g,z,B);
        fflush(stdout);
        assert(z==0);
    }
    return out;
}
int main(){
    for(int j=2;j*j<=p;j++) assert(p%j);
    pw[0]=1;
    for(int i=1;i<=12;i++) pw[i]=pw[i-1]*p;
    w[p-1]=1;
    for(int j=p-1;j>0;j--) w[j-1]=(pw[11]-j*w[j]%pw[11])%pw[11];
    for(int j=2;j<p;j++) spare.push_back(j);
    for(int v=0;v<2;v++) {
    // First digit: ten weights congruent up to sign to binary powers times a unit.
    vector<int> code;
    for(int t=1;t<p&&code.size()<10;t++){
        code.clear();
        int x=t;
        for(int i=0;i<10;i++){
            auto j=find_if(spare.begin(),spare.end(),[&](int u){return w[u]%p==(Z)x||w[u]%p==(Z)(p-x);});
            if(j==spare.end() || find(code.begin(),code.end(),*j)!=code.end()) break;
            code.push_back(*j);
            x=(x*2)%p;
        }
    }
    assert(code.size()==10);
    for(int j:code) spare.erase(find(spare.begin(),spare.end(),j));
    assert(spare.size()==997-10*v);
    }
    // Deterministic permutation, independently reproducible.
    uint64_t state=12345;
    for(size_t i=spare.size();i>1;i--){
        state=state*6364136223846793005ULL+1442695040888963407ULL;
        swap(spare[i-1],spare[state%i]);
    }
    for(int v=0;v<2;v++) for(int d=1;d<=4;d++) node(d,(15<<d)+4+(v==1&&d==1),2*d+1);
    assert(cursor==933);
    puts("Two disjoint alphabets through p^9 certified.");
}
