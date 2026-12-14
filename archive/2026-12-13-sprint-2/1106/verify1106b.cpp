// Independent partition-prime verification using Jacobi theta identities
// and a block batch-GCD test. g++ -O3 -fopenmp -std=c++17 verify1106b.cpp -lgmpxx -lgmp -o verify1106b
// OMP_NUM_THREADS=3 ./verify1106b 500000
#include <algorithm>
#include <vector>
#include <string>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <gmpxx.h>
using namespace std;
using Big=mpz_class;
const int B=32768;
vector<Big> p;
void partitions(int n){
    // Q=P^2 satisfies theta4(z)*Q(z)=P(z^2).
    // Gauss's triangular identity gives P(z)=psi(z)*Q(z^2).
    vector<Big> Q(n/2+1);
    vector<int> tri[2];
    for(int j=0;j*(j+1)/2<=n;j++){
        int t=j*(j+1)/2; tri[t%2].push_back(t);
    }
    p.resize(n+1);p[0]=1;Q[0]=1;
    for(int i=1;i<=n;i++){
        if(i%2==0){
            int m=i/2;
            Big c;
            for(int j=1;j*j<=m;j++){
                if(j%2)c+=Q[m-j*j];else c-=Q[m-j*j];
            }
            Q[m]=2*c;
            if(m%2==0)Q[m]+=p[m/2];
        }
        for(int t:tri[i%2]){
            if(t>i)break;
            p[i]+=Q[(i-t)/2];
        }
        if(p[i]<=0)throw logic_error("nonpositive partition count");
    }
}
Big mul(int a,int b){
    if(b==a+1)return p[a];
    int m=(a+b)/2;
    return mul(a,m)*mul(m,b);
}
Big fresh(const Big& m,const Big& h){
    // gcd(m,h^(2^j))=gcd(m,gcd(m,h)^(2^j)).
    // Square known common part until it no longer grows or covers m.
    Big d=gcd(m,h);
    while(d!=m){
        Big x=d*d;
        Big e=gcd(m,x);
        if(e==d)break;
        d=std::move(e);
    }
    return m/d;
}
struct Tree {
    int base;
    vector<Big> a;
    Tree(int l,int r):base(l),a(2*B,1){
        for(int i=l;i<r;i++)a[B+i-l]=p[i];
        for(int i=B-1;i>=1;i--)a[i]=a[2*i]*a[2*i+1];
    }
    void audit(int i,const Big& h,vector<int>& fail){
        if(a[i]==1)return;
        // h = global product modulo a[i]^2.
        if(i>=B){
            if(!mpz_divisible_p(h.get_mpz_t(),a[i].get_mpz_t()))throw logic_error("invalid residue");
            Big z=h/a[i];
            if(fresh(a[i],z)==1)fail.push_back(base+i-B);
            return;
        }
        for(int j=2*i;j<=2*i+1;j++)
            if(a[j]>1)audit(j,h%(a[j]*a[j]),fail);
    }
};
int main(int argc,char**argv){
    int n=argc>1?stoi(argv[1]):500000;
    if(n<117||n>1000000)throw invalid_argument("N outside [117,1000000]");
    partitions(n);
    cout<<"p("<<n<<")="<<p[n]<<endl;
    // Independent base count: strip prime divisors with a sieve through sqrt(p(116)).
    long L=mpz_class(sqrt(p[116])).get_si()+1;
    vector<char> prime(L+1,1);
    set<unsigned long> found;
    for(long t=2;t<=L;t++)if(prime[t])for(long j=t*t;j<=L;j+=t)prime[j]=0;
    for(int i=1;i<=116;i++){
        if(!p[i].fits_ulong_p())throw logic_error("64-bit unsigned long required");
        unsigned long v=p[i].get_ui();
        for(long t=2;t<=L;t++)if(prime[t]&&v%t==0){
            found.insert(t);while(v%t==0)v/=t;
        }
        if(v>1)found.insert(v);
        if(i==115||i==116)cout<<"F("<<i<<")="<<found.size()<<endl;
        if((i==115&&found.size()!=115)||(i==116&&found.size()!=117))throw logic_error("base mismatch");
    }
    // To keep memory small, use groups of four consecutive blocks.
    // Every term is tested against every other term up to the end of its group.
    for(int l=117;l<=n;l+=4*B){
        int h=min(n+1,l+4*B);
        int nb=(h-l+B-1)/B;
        vector<Big> c(nb);
        #pragma omp parallel for schedule(dynamic)
        for(int j=0;j<nb;j++)c[j]=mul(l+j*B,min(h,l+(j+1)*B));
        static Big all=mul(1,117);
        Big group=1;
        if(nb==4)group=(c[0]*c[1])*(c[2]*c[3]);else for(auto &x:c)group*=x;
        all*=group;
        vector<vector<int>> fail(nb);
        #pragma omp parallel for schedule(dynamic)
        for(int j=0;j<nb;j++){
            Tree tree(l+j*B,min(h,l+(j+1)*B));
            if(tree.a[1]!=c[j])throw logic_error("subproduct mismatch");
            tree.audit(1,all%(c[j]*c[j]),fail[j]);
        }
        cout<<"["<<l<<","<<h-1<<"] without a private prime among p(1)..p("<<h-1<<"):";
        int bad=0;
        for(auto& V:fail)for(int i:V){
            ++bad;cout<<' '<<i;
            // Such exceptions only need a prime absent from preceding terms.
            Big m=p[i],earlier=1;
            for(int t=1;t<i;t++)earlier=earlier*p[t]%m;
            if(fresh(m,earlier)==1){cerr<<"Failure at "<<i<<endl;return 1;}
        }
        if(!bad)cout<<" none";
        cout<<"\nAll "<<h-l<<" have a fresh prime, including "<<bad<<" rechecked directly."<<endl;
    }
    cout<<"Verified F(i)>i for 116 <= i <= "<<n<<endl;
}

