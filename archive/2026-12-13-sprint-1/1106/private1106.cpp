// Private prime divisors of partition values. Build and run:
// g++ -O3 -std=c++17 private1106.cpp -lgmpxx -lgmp -o private1106
// ./private1106 250000
#include <iostream>
#include <gmpxx.h>
#include <vector>
#include <stdexcept>
#include <string>
using namespace std;
using Z=mpz_class;
int last=0,failures=0;
long long successes=0;
void visit(int l,int r,const Z& outside,const vector<Z>& t,int v){
    // outside = product of all p(i) outside this node, modulo t[v].
    // The children include the entire sibling product in their outside residue.
    if(l==r){
        Z u=t[v];
        for(;;){
            Z g=gcd(u,outside);
            if(g==1)break;
            u/=g;
        }
        if(u==1){last=l;failures++;cout<<l<<" ";}
        else successes++;
        return;
    }
    int m=l+(r-l)/2;
    visit(l,m,(outside*t[v*2+1])%t[v*2],t,v*2);
    visit(m+1,r,(outside*t[v*2])%t[v*2+1],t,v*2+1);
}
void build(const vector<Z>& p,int l,int r,vector<Z>& t,int v){
    if(l==r){t[v]=p[l];return;}
    int m=l+(r-l)/2;
    build(p,l,m,t,v*2);
    build(p,m+1,r,t,v*2+1);
    t[v]=t[v*2]*t[v*2+1];
}
int main(int argc,char**argv){
    int n=argc>1?stoi(argv[1]):250000;
    if(n<2||n>1000000)throw invalid_argument("invalid N");
    vector<Z> p(n+1);p[0]=1;
    vector<int> offset;
    for(int j=1;j*(3*j-1)/2<=n;j++){
        offset.push_back(j*(3*j-1)/2);
        offset.push_back(j*(3*j+1)/2);
    }
    for(int i=1;i<=n;i++){
        for(int j=0;j<(int)offset.size()&&offset[j]<=i;j++){
            if((j&2)==0)p[i]+=p[i-offset[j]];
            else p[i]-=p[i-offset[j]];
        }
        if(p[i]<1)throw logic_error("negative p");
    }
    cout<<"p("<<n<<")="<<p[n]<<endl;
    // The tree over blocks first, then independent local trees, to save memory.
    int size=16384;
    vector<Z> roots;
    for(int a=1;a<=n;a+=size){
        int b=min(n,a+size-1);
        vector<Z> t(4*(b-a+1));
        build(p,a,b,t,1);
        roots.push_back(t[1]);
    }
    cout<<"All indices without a private prime in 1.."<<n<<":"<<endl;
    for(int a=1;a<=n;a+=size){
        int b=min(n,a+size-1),index=(a-1)/size;
        vector<Z> t(4*(b-a+1));
        build(p,a,b,t,1);
        Z outside=1;
        for(int j=0;j<(int)roots.size();j++)if(j!=index)outside=(outside*roots[j])%t[1];
        visit(a,b,outside,t,1);
        cout<<flush;
        cerr<<"Checked through "<<b<<"; last failure "<<last<<endl;
    }
    if(failures+successes!=n)throw logic_error("count mismatch");
    cout<<"\nPrivate prime: "<<successes<<" of "<<n<<" terms. Last failure: "<<last<<endl;
}

