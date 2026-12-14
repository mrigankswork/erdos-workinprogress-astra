// Exact admissible minimum sums, C++17. Coordinates internally divided by 2.
// Build: g++ -O3 -std=c++17 exact.cpp -o exact
// Run: ./exact 100 > results.tsv
#include <algorithm>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <set>
#include <vector>
#include <string>
using namespace std;

using U=uint64_t;
int k,upper,words;
long long nodes;
vector<int> primes;
vector<vector<vector<U>>> keep;
set<vector<int>> winners;

// All entries are half of true coordinates. Odd prime constraints unchanged.
int violation(const vector<int>& a) {
    vector<int> seen(a.size()+1,0);
    for(int p:primes) {
        if (p>(int)a.size()) break;
        int left=p;
        for(int x:a) { int z=x%p; if(seen[z]!=p) {seen[z]=p;if(!--left)return p;} }
    }
    return 0;
}
void visit(const vector<U>& alive) {
    ++nodes;
    int sum=0;
    vector<int> a;
    a.reserve(k);
    for(int i=0;i<words && (int)a.size()<k;++i)
        for(U bits=alive[i];bits && (int)a.size()<k;bits&=bits-1) {
            int x=(i<<6)+__builtin_ctzll(bits);
            a.push_back(x);sum+=x;
        }
    if((int)a.size()<k||sum>upper)return;
    int chosen=0;
    vector<int> seen(k+1,0);
    for(int p:primes) {
        if (p>k) break;
        int left=p;
        for(int x:a) {
            int z=x%p;
            if(seen[z]!=p) {seen[z]=p;--left;}
        }
        if(!left){chosen=p;break;}
    }
    if(!chosen){
        if(sum<upper) {winners.clear();upper=sum;}
        winners.insert(a);
        return;
    }
    vector<U> next(words);
    vector<int> lost(chosen),cnt(chosen);
    for(int x:a){lost[x%chosen]+=x;cnt[x%chosen]++;}
    int first=a.back()+1;
    vector<int> tail(1,0);
    const int ma=*max_element(cnt.begin(),cnt.end());
    for(int wi=(first>>6);wi<words&&(int)tail.size()<=ma;wi++){
        U bits=alive[wi];
        if(wi==(first>>6)) bits &= (~U(0)<<(first&63));
        for(;bits&&(int)tail.size()<=ma;bits&=bits-1)
            tail.push_back(tail.back()+((wi<<6)+__builtin_ctzll(bits)));
    }
    vector<pair<int,int>> branches;
    for(int r=1;r<chosen;++r)if(cnt[r]<(int)tail.size()){
        int bound=sum-lost[r]+tail[cnt[r]];
        if(bound<=upper)branches.emplace_back(bound,r);
    }
    sort(branches.begin(),branches.end());
    for(auto [bound,r]:branches) {
        if(bound>upper)break;
        for(int i=0;i<words;++i)next[i]=alive[i]&keep[chosen][r][i];
        visit(next);
    }
}
int main(int argc,char**argv){
    int limit=argc==2 ? stoi(argv[1]):80;
    if(limit<1||limit>1000)return 1;
    for(int p=3;p<=limit;p+=2){
        bool yes=true;for(int d=3;d*d<=p;d+=2)if(p%d==0)yes=false;
        if(yes)primes.push_back(p);
    }
    vector<int> greedy;
    int gsum=0,prev=0;
    cout<<"k\tminimum_sum\tgreedy_sum\tn_minimizers\tnodes\twitness\n";
    for(k=1;k<=limit;++k){
        for(int x=greedy.empty()?0:greedy.back()+1;;++x){
            greedy.push_back(x);if(!violation(greedy))break;greedy.pop_back();
        }
        gsum+=greedy.back();
        upper=gsum;
        if(!winners.empty()){
            for(const auto &a:winners) {
                vector<int> b=a;
                for(int x=a.back()+1;prev+x<upper;++x) {
                    b.push_back(x);if(!violation(b)){upper=prev+x;break;}b.pop_back();
                }
            }
        }
        winners.clear();
        int mx=upper-prev;
        words=(mx+64)/64;
        keep.clear();keep.resize(k+1);
        for(int p:primes){
            if(p>k)break;
            keep[p].resize(p,vector<U>(words,~U(0)));
            for(int x=0;x<=mx;++x)keep[p][x%p][x>>6]^=U(1)<<(x&63);
        }
        vector<U> initial(words,~U(0));
        initial.back()>>=63-(mx&63);
        nodes=0;
        visit(initial);
        if(winners.empty())return 2;
        prev=upper;
        cout<<k<<"\t"<<2*upper<<"\t"<<2*gsum<<"\t"<<winners.size()<<"\t"<<nodes<<"\t";
        for(int x:*winners.begin())cout<<2*x<<",";
        cout<<endl;
    }
}

