// C++17; all pass/fail decisions are rational integer inequalities.
// Pass H and ceil(10^12 D_H(1/3,2/5,1/2)) from the independent driver.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <numeric>
#include <vector>
#include <algorithm>
#include <array>
using namespace std;
using I=int64_t;
const I S=1000000000000LL;
struct F{int n,d;};
bool lt(F a,F b) {return (I)a.n*b.d<(I)b.n*a.d;}
int H; I baseline;
const F w[4]={{1,7},{1,3},{2,5},{1,2}};
vector<F> v;

I nodes=0,pruned=0,leaves=0;
I low(F x,int h) {
    I t=(I)x.n*h; int a=t/x.d, r=t%x.d;
    if(!r && a)return 0;
    I v1=a?S*r/((I)h*a*x.d):S;
    I v2=S*(x.d-r)/((I)h*(h-a-1)*x.d);
    return min(v1,v2);
}
bool internal(F l,F r,int h) {
    // exists integer j with 0<j<h strictly between h*l and h*r?
    return (I)((I)l.n*h/l.d+1)*r.d < (I)r.n*h;
}
I rceil(I n,I d){return (n+d-1)/d;}
bool verify(array<int,4> l,array<int,4> u){
 ++nodes;
 if(l[0]>u[1] || l[1]>u[2] || l[2]>u[3])return true;
 int split=-1;
 for(int i=0;i<4;i++) {
   if(u[i]-l[i]<=1)continue;
   if(split<0 || u[i]-l[i]>u[split]-l[split])split=i;
 }
 bool far=false;
 for(int i=0;i<4;i++){
   F a=v[l[i]],b=v[u[i]],z=w[i];
   if(50LL*(a.n*z.d-z.n*a.d)>=(I)a.d*z.d || 50LL*(z.n*b.d-b.n*z.d)>=(I)b.d*z.d)far=true;
 }
 int bits=0; bool exact_corner=false;
 I goal[16]={}, got[16]={};
 for(int b=0;b<16;b++){
    int ix[4];
    bool w0=true;
    I q=0;
    for(int i=0;i<4;i++){
       ix[i]=(b&(1<<i))?u[i]:l[i];
       F f=v[ix[i]],z=w[i];
       int e=abs(f.n*z.d-z.n*f.d);
       if(e)w0=false;
       q=max(q,rceil(S*e,100LL*f.d*z.d));
    }
    if(split<0&&(ix[0]>ix[1]||ix[1]>ix[2]||ix[2]>ix[3]))continue;
    if(w0){exact_corner=true;continue;}
    bits|=1<<b; goal[b]=far?12382000000LL:baseline+q;
 }
 for(int h=2;h<=H && bits;h++){
    I dc[4][2];
    bool kink=false;
    for(int i=0;i<4;i++){
       F a=v[l[i]],b=v[u[i]];
       if(internal(a,b,h)){kink=true;break;}
       dc[i][0]=low(a,h);dc[i][1]=low(b,h);
    }
    if(kink)continue;
    int tmp=bits;
    while(tmp){
       int b=__builtin_ctz((unsigned)tmp);
       tmp&=tmp-1;
       got[b]+=min({dc[0][b&1],dc[1][(b>>1)&1],dc[2][(b>>2)&1],dc[3][b>>3]});
       if(got[b]>=goal[b])bits^=1<<b;
    }
 }
 if(!bits && (!exact_corner || split<0)){++pruned;if(split<0)++leaves;return true;}
 if(split<0){
   int b=__builtin_ctz((unsigned)bits); F x=v[(b&1)?u[0]:l[0]],y=v[(b&2)?u[1]:l[1]],z=v[(b&4)?u[2]:l[2]];
   printf("failed %d/%d %d/%d %d/%d margin=%lld\n",x.n,x.d,y.n,y.d,z.n,z.d,(long long)(got[b]-goal[b]));return false;
 }
 auto a=l,b=u;int m=(l[split]+u[split])/2;
 a[split]=b[split]=m;
 return verify(l,b)&&verify(a,u);
}
int main(int argc,char **argv){
 if(argc!=3)return 1; H=atoi(argv[1]); baseline=atoll(argv[2]);
 v.push_back({0,1});
 for(int d=2;d<=H;d++)for(int n=1;2*n<=d;n++)if(gcd(n,d)==1)v.push_back({n,d});
 sort(v.begin(),v.end(),lt);
 int n=v.size()-1;
 bool ok=verify({0,0,0,0},{n,n,n,n});
 printf("H=%d grid=%d nodes=%lld pruned=%lld leaf=%lld status=%s\n",H,n+1,(long long)nodes,(long long)pruned,(long long)leaves,ok?"PASS":"FAIL");return ok?0:1;
}
