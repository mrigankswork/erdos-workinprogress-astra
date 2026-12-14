// Independent exact verifier for the minimum sum of an admissible k-tuple.
// g++ -O3 -std=c++17 batch1204c.cpp -o batch1204c
// ./batch1204c > batch1204c.csv
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int MAXK=220, T=1024, PCOUNT=55;
vector<int> primes;
unsigned char residue[PCOUNT][T];
int greedy[MAXK];

struct Batch {
    int opt[MAXK+1]={},gt[MAXK+1]={}, witness[MAXK+1][MAXK];
    int rows[PCOUNT+1][T];
    bool fixed[PCOUNT]={};
    long long nodes=0;
    // Search all k <= limit together. Each has its own incumbent.
    void go(int dep,int n,int limit){
        ++nodes;
        int *a=rows[dep];
        int lo=limit+1,hi=0,gap=0,s=0;
        int cost[MAXK+1];
        for(int k=1;k<=limit;k++){
            s+=k<=n?a[k-1]:T+k-1-n;
            cost[k]=s;
            if(opt[k]<=s)continue;
            if(k>n)throw logic_error("raise T");
            if(k<lo)lo=k;
            hi=k;gap=max(gap,opt[k]-s);
        }
        if(!hi)return;
        int idx=0;
        for(;idx<(int)primes.size()&&primes[idx]<=hi;idx++){
            if(fixed[idx])continue;
            int p=primes[idx],miss=p;
            bool seen[MAXK]={};
            for(int j=0;j<hi;j++){
                int r=residue[idx][a[j]];
                if(!seen[r]){seen[r]=true;if(--miss==0)break;}
                if(miss>hi-1-j)break;
            }
            if(!miss)break;
        }
        if(idx==(int)primes.size()||primes[idx]>hi){
            for(int k=lo;k<=hi;k++)if(cost[k]<opt[k]){
                opt[k]=cost[k];copy(a,a+k,witness[k]);
            }
            return;
        }
        fixed[idx]=true;
        int p=primes[idx],y=(n>lo?a[lo]:T);
        auto rr=residue[idx];
        pair<int,int> C[MAXK];
        for(int r=0;r<p;r++)C[r]={0,r};
        for(int i=0;i<lo;i++)C[rr[a[i]]].first+=y-a[i];
        sort(C+1,C+p);
        for(int j=1;j<p&&C[j].first<gap;j++){
            int r=C[j].second;
            int *b=rows[dep+1];int m=0;
            for(int i=0;i<n;i++){b[m]=a[i];m+=rr[a[i]]!=r;}
            go(dep+1,m,hi);
        }
        fixed[idx]=false;
    }
    Batch(){
        iota(rows[0],rows[0]+T,0);
        for(int k=1;k<=MAXK;k++){
            copy(greedy,greedy+k,witness[k]);
            opt[k]=gt[k]=gt[k-1]+greedy[k-1];
        }
        go(0,T,MAXK);
        cerr<<"Total visited nodes: "<<nodes<<endl;
        cout<<"k,min_sum,greedy_sum,witness"<<endl;
        for(int k=1;k<=MAXK;k++){
            if(accumulate(witness[k],witness[k]+k,0)!=opt[k])throw logic_error("sum mismatch");
            cout<<k<<","<<2*opt[k]<<","<<2*gt[k]<<",";
            for(int i=0;i<k;i++)cout<<(i?" ":"")<<2*witness[k][i];
            cout<<endl;
        }
    }
};
int main(){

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
    Batch proof;
}

