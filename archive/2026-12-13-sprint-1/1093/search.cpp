// Exhaustive search, Erdos 1093, unrestricted n. g++ -O3 -march=native -std=c++17 search.cpp -o search
// ./search 190 204 : enumerate all k in the inclusive range, one line per i to stdout.
// Columns: k i #candidate_divisors #passed_prefilter #solutions [n ...].
// The two arrays of residues represent complete mixed-radix divisor lists,
// and the bitsets merely accelerate their Cartesian product.
// The final test uses all base-p digits of k for each prime p <= k.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <numeric>
using namespace std;
using U=uint64_t;
constexpr int F=12, M=7;
struct G{int p, a, q, Q; double rate;};
struct R{array<uint16_t,F> r;};
struct B{int lo,hi;};
bool digit(int n,int k,int p){
    for(;k;k/=p,n/=p)if(n%p<k%p)return false;
    return true;
}
U mul(U a,U b){assert(b && a<=UINT64_MAX/b);return a*b;}
vector<G> get_primes(int k,int i){
    vector<G> P;
    for(int p=2;p<=k;++p){
        bool prime=true;
        for(int j=2;j*j<=p;++j)if(p%j==0){prime=false;break;}
        if(!prime)continue;
        int q=1,a=0,Q=1;
        while(Q<=k)Q*=p;
        while(q<=k && i/q%p >= k/q%p){q*=p;++a;}
        assert(q<=k); // i<k means some digit fails
        q=1;
        while(q*p<=700 && q<Q)q*=p;
        double rate=0;
        for(int e=0,pe=1;e<=a;++e,pe*=p){
            double v=1.;
            for(int j=pe;j<q;j*=p){
                int d=k/j%p;
                if(j==pe)v*=(p-d-(i/j%p>=d))/(double)(p-1);
                else v*=(p-d)/(double)p;
            }
            rate+=v/(a+1);
        }
        P.push_back({p,a,q,Q,rate});
    }
    stable_sort(P.begin(),P.end(),[](G a,G b){return a.rate<b.rate;});
    return P;
}
vector<R> table(const vector<G>&P,const vector<int>&idx,U n){
    vector<R> v(n);v[0].r.fill(1);
    U b=1;
    for(int t:idx){
        int p=P[t].p;
        for(int e=1;e<=P[t].a;e++)
            for(int g=0;g<F;++g){
                int q=P[g].q;
                for(U j=e*b;j<(e+1)*b;j++)v[j].r[g]=int(v[j-b].r[g])*p%q;
            }
        b*=P[t].a+1;
    }
    assert(b==n);
    return v;
}
void unpack(vector<int>&f,const vector<G>&P,const vector<int>&idx,U j){
    for(int t:idx){
        int e=j%(P[t].a+1);j/=P[t].a+1;
        for(int c=0;c<e;c++)f.push_back(P[t].p);
    }
    assert(!j);
}
string dec(const vector<int>&f,int i){
    vector<int> d{1};
    for(int p:f){
        int c=0;for(int&x:d){c+=x*p;x=c%10;c/=10;}
        while(c){d.push_back(c%10);c/=10;}
    }
    int c=i;for(int&x:d){c+=x;x=c%10;c/=10;}
    while(c){d.push_back(c%10);c/=10;}
    string s;for(auto r=d.rbegin();r!=d.rend();++r)s+=char('0'+*r);
    return s;
}
void search(int k,int i){
    vector<G> P=get_primes(k,i);
    assert(P.size()>=F);
    // Bucket gate: prefer small number of allowed residues, even if q is small.
    int best=0;
    for(int j=1;j<6;++j)
        if(P[j].rate*(1.+P[j].q/850.)<P[best].rate*(1.+P[best].q/850.))best=j;
    swap(P[0],P[best]);
    U N=1;for(G x:P)N=mul(N,x.a+1);
    vector<int> A,C;
    U nB=1,target=min<U>(min<U>(P[0].q*700,131072),U(sqrt(double(N)))+1);
    for(int j=(int)P.size()-1;j>=0;--j)if(P[j].a){
        if(nB<target && j!=0){C.push_back(j);nB*=P[j].a+1;}
        else A.push_back(j);
    }
    U nA=N/nB;assert(nA*nB==N);
    if(nA>30000000||nB>1000000){cerr<<"Partition exceeds memory limit.\n";exit(2);}
    auto a=table(P,A,nA);auto b=table(P,C,nB);
    vector<uint8_t> pass[F];
    for(int g=0;g<F;++g){
        int q=P[g].q, p=P[g].p;
        for(int z=0;z<q;++z)pass[g].push_back(digit((z+i)%q,k%q,p));
    }
    U passed=0;vector<string> hits;
    auto check=[&](U u,U v,int start){
        const R&x=a[u];const R&y=b[v];
        for(int g=start;g<F;++g)if(!pass[g][(int(x.r[g])*y.r[g])%P[g].q])return;
        ++passed;
        vector<int> f;f.reserve(50);unpack(f,P,A,u);unpack(f,P,C,v);
        int m=1;
        for(int p:f)m=min(2*k,m*p);
        if(m+i<2*k)return;
        for(G z:P){
            int h=1;
            for(int p:f)h=h*p%z.Q;
            if(!digit(h+i,k,z.p))return;
        }
        hits.push_back(dec(f,i));
    };
    int q0=P[0].q;
    vector<vector<int>> lists(q0),bucket(q0);
    vector<bool> used(q0);
    for(U j=0;j<nB;++j)lists[b[j].r[0]].push_back(j);
    for(const auto&x:a)used[x.r[0]]=true;
    for(int r=0;r<q0;r++)if(used[r])for(int s=0;s<q0;++s)
        if(!lists[s].empty()&&pass[0][r*s%q0])bucket[r].push_back(s);
    if(N<=80000000ULL){
        for(U u=0;u<nA;++u)for(int s:bucket[a[u].r[0]])for(int v:lists[s])check(u,v,1);
    }else{
        vector<B> pos(q0);vector<int> perm;
        for(int z=0;z<q0;++z){
            pos[z].lo=perm.size()/64;
            perm.insert(perm.end(),lists[z].begin(),lists[z].end());
            while(perm.size()%64)perm.push_back(-1);
            pos[z].hi=perm.size()/64;
        }
        U W=perm.size()/64;
        vector<U> mask[M+1];
        for(int g=1;g<=M;++g){
            int q=P[g].q;
            mask[g].resize(W*q);
            vector<vector<int>> allow(q);
            for(int s=0;s<q;s++)for(int r=0;r<q;r++)if(pass[g][s*r%q])allow[s].push_back(r);
            for(U j=0;j<perm.size();++j)if(perm[j]>=0){
                int s=b[perm[j]].r[g];
                for(int r:allow[s])mask[g][W*r+j/64]|=U(1)<<(j%64);
            }
        }
        for(U u=0;u<nA;++u){
            const auto&x=a[u];
            const U*t[M+1];
            for(int g=1;g<=M;++g)t[g]=mask[g].data()+W*x.r[g];
            for(int s:bucket[x.r[0]]){
                for(int w=pos[s].lo;w<pos[s].hi;++w){
                    U h=t[1][w]&t[2][w]&t[3][w];
                    if(!h)continue;
                    h&=t[4][w]&t[5][w]&t[6][w]&t[7][w];
                    while(h){
                        int v=perm[64*w+__builtin_ctzll(h)];
                        assert(v>=0);check(u,v,M+1);h&=h-1;
                    }
                }
            }
        }
    }
    cout<<k<<' '<<i<<' '<<N<<' '<<passed<<' '<<hits.size();
    for(auto&s:hits)cout<<' '<<s;
    cout<<'\n';
}
int main(int argc,char**argv){
    assert(argc==3||argc==5);int l=atoi(argv[1]),h=atoi(argv[2]);assert(l>=37&&h<=400&&h>=l);
    for(int k=l;k<=h;k++){
        int start=0,stop=k;
        if(argc==5){start=atoi(argv[3]);stop=atoi(argv[4]);assert(start>=0&&stop<=k&&stop>start);}
        for(int i=start;i<stop;++i)search(k,i);
        cout.flush();cerr<<k<<" done\n";
    }
}

