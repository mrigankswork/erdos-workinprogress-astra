// Exact binary repair certificate for jumps top digit pair in the last row for jump 13 at p=1009.
// Build: g++ -std=c++17 -O3 verify_404_spare_top13.cpp -o verify_404_spare_top13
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
int cursor, mode;
struct Big{Z high; int low;};
Big bigw[p],bigQ;
bool even_mode=false;
using List=vector<Z>;
// For a node of depth d, assigned c disjoint coefficients,
// output all subset sums accepted by the tree modulo p^g,
// divided by the imposed factor p^(2d-1) in the first row, p^(2d) in the second (or 1 for d=0).
List node(int d,int c,int g) {
    int start=cursor;
    if(d==2 && g==13 && start%240==0 && mode==0){
        mode=1;
        List base=node(d,c,g);
        cursor=start;
        mode=2;
        List extra=node(d,c,g);
        mode=0;
        base.insert(base.end(),extra.begin(),extra.end());
        return base;
    }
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
    // For an exceptional sibling pair, residues 1, p-1 sum to p.
    // Assign their combined extra carry of 1 to the first sibling only.
    int goal=(d==1 && mode==2)?(start%60==0?1:p-1):0;
    for(size_t u=0;u<b.size();u++) {
        Z t=b[u];
        int k=br.empty()?(int)(t%Q):br[u];
        Z hi=(br.empty()?t/Q:t)+(k>goal)+(goal==1);
        for(int i=head[(goal+Q-k)%Q];i>=0;i=next[i]) {
            Z val=a[i]+hi;
            val%=R;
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
    uint64_t state=12345;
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
    for(int j=0;j<p;j++) if(j>=24&&(j<64||j>=89)) spare.push_back(j);
    for(size_t i=spare.size();i>1;i--){
        state=state*6364136223846793005ULL+1442695040888963407ULL;
        swap(spare[i-1],spare[state%i]);
    }
    cursor=0;
    node(6,960,13);
    assert(cursor==960);
    puts("Final row supplied the two top digits at jump 13 with both alphabets reserved.");
}
