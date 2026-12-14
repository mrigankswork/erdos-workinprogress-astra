// Erdos 1106. Build: g++ -O3 -std=c++17 p1106.cpp -lgmpxx -lgmp -o p1106
// Example: ./p1106 100000
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <vector>
#include <set>
#include <stdexcept>
#include <string>
using namespace std;
using Z=mpz_class;
struct Tree {
    // Every node stores the exact product of its leaves.
    int start,n;
    vector<Z> prod;
    vector<int> fails;
    int minbits=1000000000, mini=0;
    Tree(const vector<Z>& p,int a,int b):start(a),n(b-a),prod(4*n){build(p,1,0,n);}
    void build(const vector<Z>&p,int v,int l,int h){
        if(h-l==1){prod[v]=p[start+l];return;}
        int m=(l+h)/2; build(p,v*2,l,m);build(p,v*2+1,m,h);
        prod[v]=prod[v*2]*prod[v*2+1];
    }
    void visit(int v,int l,int h,const Z& prev){
        // Invariant: prev = product of all earlier p(i) modulo prod[v].
        if(h-l==1){
            Z r=prod[v],g;
            while(r>1){
                mpz_gcd(g.get_mpz_t(),r.get_mpz_t(),prev.get_mpz_t());
                if(g==1) break;
                mpz_divexact(r.get_mpz_t(),r.get_mpz_t(),g.get_mpz_t());
            }
            if(r==1) fails.push_back(start+l);
            int bits=mpz_sizeinbase(r.get_mpz_t(),2);
            if(bits<minbits){minbits=bits;mini=start+l;}
            return;
        }
        int m=(l+h)/2;
        visit(v*2,l,m,prev%prod[v*2]);
        visit(v*2+1,m,h,(prev*prod[v*2])%prod[v*2+1]);
    }
};
int main(int argc,char**argv){
    int N=argc>1?stoi(argv[1]):100000;
    if(N<116 || N>10000000) throw invalid_argument("N outside [116,10000000]");
    vector<Z> p(N+1); p[0]=1;
    for(int i=1;i<=N;i++){
        for(int j=1;;j++){
            int u=j*(3*j-1)/2;
            if(u>i)break;
            if(j&1){p[i]+=p[i-u];if(u+j<=i)p[i]+=p[i-u-j];}
            else   {p[i]-=p[i-u];if(u+j<=i)p[i]-=p[i-u-j];}
        }
        if(p[i]<1) throw logic_error("nonpositive partition number");
    }
    cout<<"p("<<N<<")="<<p[N]<<endl;
    Z prefix=1;
    set<unsigned long> seen;
    for(int i=1;i<=116;i++){
        if(!p[i].fits_ulong_p())throw logic_error("use 64-bit unsigned long");
        auto a=p[i].get_ui();
        for(unsigned long d=2;d<=a/d;d++)if(a%d==0){
            seen.insert(d);while(a%d==0)a/=d;
        }
        if(a>1)seen.insert(a);
        prefix*=p[i];
        if(i>=115) cout<<"F("<<i<<")="<<seen.size()<<endl;
        if((i==115&&seen.size()!=115)||(i==116&&seen.size()!=117))throw logic_error("wrong base");
    }
    for(int a=117;a<=N;){
        int b=min(N+1,a+min(a,32768));
        Tree tree(p,a,b); tree.visit(1,0,b-a,prefix%tree.prod[1]);
        if(!tree.fails.empty()){
            for(int bad:tree.fails)cerr<<"NO NEW PRIME: "<<bad<<endl;
            return 1;
        }
        cout<<"["<<a<<","<<b-1<<"] every term has a fresh prime; smallest fresh part in bits: "<<tree.minbits<<" at "<<tree.mini<<endl;
        if(b<=N)prefix*=tree.prod[1];
        a=b;
    }
    cout<<"PROVED: F(n)>=n+1 for every 116 <= n <= "<<N<<endl;
}

