// Exhaustive graph generator for the 12-ball contact bound. C++17.
// Usage: g++ -std=c++17 -O3 gen12.cpp -o gen12 && ./gen12 > candidates.txt
#include <algorithm>
#include <array>
#include <iostream>
#include <cstdint>
#include <cstdlib>
#include <cassert>
using namespace std;
using U=unsigned;
constexpr int MAXN=12;
int n=12,m=34,delta=5;
int d[MAXN]; U A[MAXN],ALL;
long long nodes=0, leaves=0, survivors=0;
int pc(U x){return __builtin_popcount(x);}
U bit(int x){return U(1)<<x;}
bool edge(int i,int j){return A[i]&bit(j);}
#define EACH(i,Q) for(U _##i=(Q),i; _##i && ((i=__builtin_ctz(_##i)),true); _##i&=_##i-1)
bool tetra_ok(int a,int b,int c,int e){
    int x[4]={a,b,c,e};
    U outside=ALL^(bit(a)|bit(b)|bit(c)|bit(e));
    // H1, H2: opposite edges.
    for(int j=1;j<=3;++j){
        int u=x[j],v=x[j%3+1],w=x[(j+1)%3+1];
        U R=A[a]&A[u]&outside,S=A[v]&A[w]&outside;
        EACH(r,R)EACH(s,S)
            if(r==s || edge(r,s) || (A[r]&A[s]&outside))return false;
    }
    // H3: c is the common end of the two supported edges, a the unused vertex.
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)if(i!=j){
        int a0=x[i],c0=x[j],b0=-1,d0=-1;
        for(int h=0;h<4;++h)if(h!=i&&h!=j){
            if(b0==-1)b0=x[h];else d0=x[h];
        }
        U R=A[b0]&A[c0]&outside,S=A[c0]&A[d0]&outside;
        EACH(r,R)EACH(s,S)
            if(r!=s && (A[r]&A[s]&A[a0]&outside))return false;
    }
    return true;
}
bool all_tetra_ok(){
    for(int i=0;i<n;i++) {
        U L=A[i]&~(bit(i+1)-1);
        EACH(j,L) {
            U K=L&A[j]&~(bit(j+1)-1);
            EACH(k,K) EACH(l,K&A[k]&~(bit(k+1)-1))
                if(!tetra_ok(i,j,k,l))return false;
        }
    }
    return true;
}
bool circles_ok(){
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        U C=A[i]&A[j]; int r=pc(C);
        if(r<3)continue;
        U out=ALL^(C|bit(i)|bit(j));
        int order[5],t=0;U must[MAXN]={};
        int e=0;
        EACH(x,C){
            order[t++]=x;
            e+=pc(A[x]&C);
            EACH(y,C)if(x!=y && (edge(x,y) || (A[x]&A[y]&out)))must[x]|=bit(y);
            if(pc(must[x])>2)return false;
        }
        if(edge(i,j)&&e>=2*r)return false;
        bool ok=false;
        do{
            ok=true;
            for(int a=0;a<r;a++)
                if(must[order[a]]&~(bit(order[(a+1)%r])|bit(order[(a+r-1)%r]))){ok=false;break;}
            if(ok)break;
        }while(next_permutation(order+1,order+r));
        if(!ok)return false;
    }
    return true;
}
void row(int i);
void fillrow(int i,int j,int rem){
    if(rem<0 || rem>n-j)return;
    if(j<n){
        int t=d[j]-pc(A[j]); // edge (i,j) not assigned yet
        if(t<0 || t>n-i-1)return;
        bool forbidden=j>i+1 && d[j]==d[j-1] && A[j]==A[j-1];
        // If j-1 was selected, its current mask contains i and differs from A[j].
        if(rem && t && !forbidden){
            A[i]|=bit(j); A[j]|=bit(i);
            fillrow(i,j+1,rem-1);
            A[i]^=bit(j); A[j]^=bit(i);
        }
        if(t<n-i-1)fillrow(i,j+1,rem);
        return;
    }
    for(int j=0;j<i;j++){
        if(d[i]==d[j]){
            U diff=(A[i]^A[j])&~(bit(i)|bit(j));
            if(diff && (A[i]&(diff&-diff)))return; // row j must be lexicographically first
        }
        U C=A[i]&A[j];
        if(pc(C)>5)return;
        if(pc(C)>=3)for(int h=0;h<j;h++)if(pc(C&A[h])>=3)return;
    }
    if(i==n-1){
        leaves++;
        if(!all_tetra_ok()||!circles_ok())return;
        survivors++;
        for(int x=0;x<n;x++)cout<<A[x]<<(x+1==n?'\n':' ');
        return;
    }
    if((i==5 || i==8) && !all_tetra_ok())return;
    row(i+1);
}
void row(int i){
    nodes++;
    fillrow(i,i+1,d[i]-pc(A[i]));
}
void degree(int i,int total,int top){
    if(i==n){
        if(total)return;
#ifdef ASCENDING
        reverse(d,d+n);
#endif
        row(0);
#ifdef ASCENDING
        reverse(d,d+n);
#endif
        for(int x=0;x<n;x++)cerr<<d[x]<<',';
        cerr<<" cumulative nodes "<<nodes<<" leaves "<<leaves<<" survivors "<<survivors<<'\n';
        return;
    }
    for(int v=min(top,total-(n-i-1)*delta);v>=delta&&v*(n-i)>=total;v--){
        d[i]=v; degree(i+1,total-v,v);
    }
}
int main(int argc,char**argv){
    if(argc==4){n=atoi(argv[1]);m=atoi(argv[2]);delta=atoi(argv[3]);}
    assert(n>=5&&n<=MAXN);
    ALL=bit(n)-1;
    degree(0,2*m,n-1);
    if(!cout.flush())return 1;
    return 0;
}

