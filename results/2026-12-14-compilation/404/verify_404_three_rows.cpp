// Exact binary repair certificate for jumps through 13 in three rows at p=1009.
// Build: g++ -std=c++17 -O3 verify_404_three_rows.cpp -o verify_404_three_rows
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
struct Big{Z high; int low;};
Big bigw[p],bigQ;
bool even_mode=false;
using List=vector<Z>;
// For a node of depth d, assigned c disjoint coefficients,
// output all subset sums accepted by the tree modulo p^g,
// divided by the imposed factor p^(2d-1) in the first row, p^(2d) in the second (or 1 for d=0).
List node(int d,int c,int g) {
    if(d==0) {
        assert(c>0 && c<=21);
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
    int Q=(d==1&&!even_mode?p:B);
    List a,b;
    vector<int> ar,br;
    if (d==1 && g==13) {
        // At the first merge only, represent 13-digit leaf values by
        // quotient and remainder on division by p. Quotient fits in Z.
        auto leaf=[&](int bits,List& high,vector<int>& low) {
            vector<Big> words(1,Big{0,0});
            words.reserve(1<<bits);
            for(int i=0;i<bits;i++) {
                Big u=bigw[spare.at(cursor++)];
                int m=words.size();
                for(int l=0;l<m;l++){
                    Big z=words[l]; z.high+=u.high; z.low+=u.low;
                    if(z.low>=p){z.low-=p;z.high++;}
                    if(z.high>=pw[12]) z.high-=pw[12];
                    words.push_back(z);
                }
            }
            for(Big x:words){
                high.push_back(x.high);
                low.push_back(x.low);
            }
        };
        leaf(c/2,a,ar);leaf(c-c/2,b,br);
    } else {
        a=node(d-1,c/2,g); b=node(d-1,c-c/2,g);
    }
    int e=g-2*d+(even_mode?0:1);
    assert(e>=2);
    Z R=pw[e];
    vector<int> head(Q,-1),next(a.size());
    for(int i=0;i<(int)a.size();i++) {
        int k=ar.empty()?(int)(a[i]%Q):ar[i]; if(ar.empty()) a[i]/=Q;
        next[i]=head[k];head[k]=i;
    }
    List out;
    bool last=(e==2);
    vector<unsigned char> seen(last?B:0);
    if(!last) out.reserve(a.size()*b.size()/Q*11/10);
    for(size_t u=0;u<b.size();u++) {
        Z t=b[u];
        int k=br.empty()?(int)(t%Q):br[u];
        Z hi=(br.empty()?t/Q:t)+(k!=0);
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
    // Two rows before terminal: normalize to its first coefficient at n=0.
    w[p-1]=1;
    for(int j=p-1;j>0;j--) w[j-1]=(pw[11]-(2*p+j)*w[j]%pw[11])%pw[11];
    for(int j=0;j<p;j++) if(j>=24&&(j<64||j>=89)) spare.push_back(j);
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
    assert(spare.size()==950);
    // Deterministic permutation, independently reproducible.
    uint64_t state=12345;
    for(size_t i=spare.size();i>1;i--){
        state=state*6364136223846793005ULL+1442695040888963407ULL;
        swap(spare[i-1],spare[state%i]);
    }
    for(int d=1;d<=5;d++) node(d,(15<<d)+4,2*d+1);
    assert(cursor==950);
    puts("First row covered 11 digits.");
    // Middle row: offsets relative to n-p-1. Split the top digit to avoid overflow.
    even_mode=true;
    w[p-1]=1;
    for(int j=p-1;j>0;j--){
        Z a=w[j]%pw[11], b=w[j]/pw[11];
        Z m=(a*(p+j)+(b*j%p)*pw[11])%pw[12];
        w[j-1]=(pw[12]-m)%pw[12];
    }
    cursor=0;
    node(5,644,12);
    assert(cursor==644);
    puts("Middle row added another two digits.");
    even_mode=false;
    // bigw[j] denotes p * high + low modulo p^13.
    bigw[p-1]={0,1};
    for(int j=p-1;j>0;j--){
        Z a=bigw[j].high%pw[11], b=bigw[j].high/pw[11];
        int L=j*bigw[j].low;
        Z H=(a*j+(b*j%p)*pw[11]+L/p)%pw[12];
        int lo=L%p;
        bigw[j-1]={(pw[12]-H-(lo!=0))%pw[12],(p-lo)%p};
    }
    spare.clear();
    for(int j=0;j<p;j++) spare.push_back(j);
    for(size_t i=spare.size();i>1;i--){
        state=state*6364136223846793005ULL+1442695040888963407ULL;
        swap(spare[i-1],spare[state%i]);
    }
    cursor=0;
    node(6,964,13);
    assert(cursor==964);
    puts("Three rows covered 15 normalized digits including a jump of 13.");
}
