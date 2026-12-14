// Independent exact verifier for the minimum sum of an admissible k-tuple.
// g++ -O3 -std=c++17 ties1204b.cpp -o ties1204b
// ./ties1204b $(seq 1 150)
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <set>
using namespace std;
constexpr int MAXK=200, T=1024, PCOUNT=50;
vector<int> primes;
unsigned char residue[PCOUNT][T];
int greedy[MAXK];
struct Solver{
    set<vector<int>> equal;
    int k, opt, gt, nprime;
    array<array<int,T>,PCOUNT+1> buf;
    array<int,MAXK> witness;
    unsigned long long nodes=0,skipped=0;
    void dfs(int dep,int count,int sum){
        ++nodes;
        if(sum>opt)return;
        if(count<k)throw logic_error("raise T");
        auto& a=buf[dep];
        // Choose first violated prime. No covered residue constraints are frozen.
        int idx=0;
        for(;idx<nprime;idx++){
            int p=primes[idx];
            bool hit[MAXK]={};int distinct=0;
            for(int j=0;j<k;j++){
                int r=residue[idx][a[j]];
                if(!hit[r]){hit[r]=true;if(++distinct==p)break;}
                if(distinct+k-1-j<p)break;
            }
            if(distinct==p)break;
        }
        if(idx==nprime){
            if(sum<opt)equal.clear();equal.emplace(a.begin(),a.begin()+k);opt=sum;copy(a.begin(),a.begin()+k,witness.begin());return;
        }
        int p=primes[idx],next=count>k?a[k]:T;
        pair<int,int> choices[MAXK];
        for(int r=0;r<p;r++)choices[r]={0,r};
        auto rr=residue[idx];
        // Deleting a class costs at least its deficits relative to the next entrant.
        for(int j=0;j<k;j++){int x=a[j];choices[rr[x]].first+=next-x;}
        sort(choices+1,choices+p);
        for(int h=1;h<p;h++){
            auto [cost,r]=choices[h];
            if(sum+cost>opt){skipped+=p-h;break;}
            auto& b=buf[dep+1];int nc=0,s=0;
            for(int j=0;j<count;j++){
                int x=a[j];if(rr[x]!=r)b[nc++]=x;
            }
            for(int j=0;j<k;j++)s+=j<nc?b[j]:T+j-nc;
            dfs(dep+1,nc,s);
        }
    }
    explicit Solver(int K):k(K){
        for(nprime=0;nprime<(int)primes.size()&&primes[nprime]<=k;nprime++);
        copy(greedy,greedy+k,witness.begin());
        gt=opt=accumulate(greedy,greedy+k,0);
        iota(buf[0].begin(),buf[0].end(),0);
        dfs(0,T,k*(k-1)/2);
        if(accumulate(witness.begin(),witness.begin()+k,0)!=opt)throw logic_error("sum mismatch");
        for(int i=0;i<nprime;i++){
            bool seen[MAXK]={};int m=0;
            for(int j=0;j<k;j++){
                int r=witness[j]%primes[i];
                if(!seen[r]){seen[r]=true;m++;}
            }
            if(m==primes[i])throw logic_error("witness inadmissible");
        }
        if(equal.empty())throw logic_error("no witnesses");
        for(const auto& w:equal){cout<<k<<","<<2*opt<<","<<2*gt<<","<<equal.size()<<",";for(int j=0;j<k;j++)cout<<(j?" ":"")<<2*w[j]; cout<<endl;}
    }
};
int main(int argc,char**argv){
    for(int p=3;p<=MAXK;p+=2){
        bool prime=true;for(int j=2;j*j<=p;j++)if(p%j==0)prime=false;
        if(prime)primes.push_back(p);
    }
    if(primes.size()>PCOUNT)return 2;
    int seen[PCOUNT][MAXK]={},g=0;
    for(int x=0;g<MAXK;x++){
        bool admit=true;
        for(int i=0;i<(int)primes.size();i++){
            int p=primes[i];int r=x%p;
            if(!seen[i][r]&&count(seen[i],seen[i]+p,1)==p-1){admit=false;break;}
        }
        if(admit){
            for(int i=0;i<(int)primes.size();i++)seen[i][x%primes[i]]=1;
            greedy[g++]=x;
        }
    }
    for(int i=0;i<(int)primes.size();i++)for(int j=0;j<T;j++)residue[i][j]=j%primes[i];
    cout<<"k,min_sum,greedy_sum,multiplicity,witness"<<endl;
    for(int idx=1;idx<argc;idx++){
        int k=stoi(argv[idx]);if(k<=0||k>MAXK)return 3;
        Solver proof(k);
    }
}

