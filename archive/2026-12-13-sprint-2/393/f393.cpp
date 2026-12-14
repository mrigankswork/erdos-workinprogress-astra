// Erdos #393. Build: g++ -std=c++17 -O3 f393.cpp -lgmpxx -lgmp -o f393
// Run: ./f393 START END > f393.csv
#include <vector>
#include <utility>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <numeric>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
struct Cand {Z val; vector<pair<int,int>> fac;};
struct Solver {
    int n,best;
    vector<int> primes,need;
    vector<Z> ans;
    vector<Cand> cand;
    Z N;
    long long nodes=0,checks=0;
    bool add(const Z& x){
        if(x<2||!mpz_divisible_p(N.get_mpz_t(),x.get_mpz_t()))return false;
        Cand z{x,{}};
        Z q=x;
        for(int i=0;q!=1&&i<(int)primes.size();i++){
            int p=primes[i],c=0;
            while(mpz_divisible_ui_p(q.get_mpz_t(),p)){mpz_divexact_ui(q.get_mpz_t(),q.get_mpz_t(),p);++c;}
            if(c)z.fac.emplace_back(i,c);
        }
        if(q!=1)throw logic_error("composite residue");
        cand.push_back(move(z));return true;
    }
    bool take(int at,vector<int>& b,vector<int>& use)const{
        for(auto [i,k]:cand[at].fac)if((b[i]-=k)<0)return false;
        use.push_back(at);return true;
    }
    bool solve(vector<int> b,vector<int> open,vector<int> use){
        nodes++;
        vector<int> sum(b.size()),degree(b.size());
        for(;;){
            fill(sum.begin(),sum.end(),0);fill(degree.begin(),degree.end(),0);
            int keep=0;
            for(int x:open){
                bool possible=true;
                for(auto [i,k]:cand[x].fac) if(b[i]<k){possible=false;break;}
                if(!possible)continue;
                open[keep++]=x;
                for(auto [i,k]:cand[x].fac){sum[i]+=k;degree[i]++;}
            }
            open.resize(keep);
            int pick=-1;
            for(int i=(int)b.size()-1;i>=0;--i){
                if(sum[i]<b[i])return false;
                if(b[i]&&(pick<0||degree[i]<degree[pick]))pick=i;
            }
            if(pick==-1){
                vector<Z> witness;
                for(int i:use)witness.push_back(cand[i].val);
                sort(witness.begin(),witness.end());
                if(witness.size()<2)return false;
                Z product=1;
                for(auto& v:witness)product*=v;
                if(product!=N||adjacent_find(witness.begin(),witness.end())!=witness.end())throw logic_error("invalid product");
                Z width=witness.back()-witness.front();
                if(width>=best)throw logic_error("bad width");
                best=width.get_si(); ans=move(witness);
                return true;
            }
            // Force every column whose removal would violate a row.
            int before=keep;keep=0;int branch=-1;
            vector<int> slack(sum.size());
            for(int i=0;i<(int)b.size();i++)slack[i]=sum[i]-b[i];
            for(int x:open){
                bool forced=false;
                for(auto [i,k]:cand[x].fac)if(k>slack[i]){forced=true;break;}
                if(forced){if(!take(x,b,use))return false;}
                else{
                    for(auto [i,k]:cand[x].fac)if(i==pick)branch=keep;
                    open[keep++]=x;
                }
            }
            open.resize(keep);
            if(keep<before)continue;
            if(branch<0)throw logic_error("missing pivot");
            int x=open[branch];
            open.erase(open.begin()+branch);
            if(solve(b,open,use))return true;
            if(!take(x,b,use))return false;
        }
    }
    void windows(int lastmin,int mincount=2){
        int end=cand.size();
        for(int l=0;l<lastmin;l++){
            for(;;){
                int r=upper_bound(cand.begin()+l,cand.end(),Z(cand[l].val+best-1),[](const Z& x,const Cand& y){return x<y.val;})-cand.begin();
                if(r-l<mincount)break;
                int v2=0;
                for(int j=l;j<r;j++) if(cand[j].fac[0].first==0)v2+=cand[j].fac[0].second;
                if(v2<need[0])break;
                vector<int> b=need,open(r-l-1),use;
                iota(open.begin(),open.end(),l+1);
                checks++;
                if(!take(l,b,use)||!solve(move(b),move(open),move(use)))break;
            }
        }
    }
    Solver(int m):n(m),best(m-2){
        if(n<3)throw invalid_argument("n>=3 required");
        mpz_fac_ui(N.get_mpz_t(),n);
        for(int j=2;j<=n;j++){
            ans.push_back(Z(j));
            bool prime=true;
            for(int p:primes){if(p>j/p)break;if(j%p==0){prime=false;break;}}
            if(prime){
                int b=0;for(int u=j;u<=n;){b+=n/u;if(u>n/j)break;u*=j;}
                primes.push_back(j);need.push_back(b);
            }
        }
        // All minima <= L, regardless of the factor count.
        const int L=16*n;
        int last=0;
        for(int j=2;j<=L+best;j++){add(Z(j));if(j==L)last=cand.size();}
        windows(last);
        // Every remaining putative improvement has minimum > L.
        for(int t=2;t<=best;t++){
            Z root;mpz_root(root.get_mpz_t(),N.get_mpz_t(),t);
            if(root<=L)break;
            cand.clear();
            Z lo=root-best;if(lo<=L)lo=L+1;
            Z hi=root+best;
            // First collect only divisors; avoid factoring a sparse list.
            vector<Z> vals;
            for(Z x=lo;x<=hi;++x)if(mpz_divisible_p(N.get_mpz_t(),x.get_mpz_t()))vals.push_back(x);
            if((int)vals.size()<t)continue;
            int maxv=0,r=0,s=0;
            for(int l=0;l<(int)vals.size();l++){
                while(r<(int)vals.size()&&vals[r]-vals[l]<best){s+=mpz_scan1(vals[r].get_mpz_t(),0);r++;}
                if(r-l>=t)maxv=max(maxv,s);
                s-=mpz_scan1(vals[l].get_mpz_t(),0);
            }
            if(maxv<need[0])continue;
            for(const auto&x:vals)add(x);
            int count=upper_bound(vals.begin(),vals.end(),root)-vals.begin();
            windows(count,t);
        }
        cout<<n<<','<<best<<','<<ans.size()<<','<<checks<<','<<nodes<<',';
        for(auto&z:ans)cout<<z<<' ';
        cout<<endl;
    }
};
int main(int argc,char** argv){
    if(argc!=3)throw invalid_argument("Usage: ./f393 START END");
    cout<<"n,width,factor_count,windows,search_nodes,factors"<<endl;
    for(int n=stoi(argv[1]);n<=stoi(argv[2]);n++)Solver s(n);
}

