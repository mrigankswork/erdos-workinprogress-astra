// Independent exhaustive verifier for Erdos 1063: truncated products and additive CRT meet-in-the-middle.
// g++ -std=c++17 -O3 -Wall -Wextra -o independent independent.cpp
// ./independent first last [positive_integer_cap] > table.csv
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using Z=__uint128_t;
using N=uint64_t;
static constexpr Z limit=Z(1)<<125;
static constexpr size_t maxlist=400000;
string show(Z n){string s;do{s.push_back(char('0'+n%10));n/=10;}while(n);reverse(s.begin(),s.end());return s;}
Z readcap(string s){Z a=0;for(char c:s){assert(c>='0'&&c<='9'&&a<limit/10);a=10*a+c-'0';}return a;}
struct Period{
 int p, q;
 // winner[r] = -2 if multiple failures at this prime; -1 if none; otherwise the sole failed index
 vector<int16_t> winner;
 Period(int prime, int k):p(prime),q(1){
  int v=0,a=0;
  for(int t=k/p;t;t/=p){v+=t;++a;q*=p;}
  q*=q;
  vector<int> z(q);z[0]=2*a;
  for(int r=p;r<q;r+=p)z[r]=1+z[r/p];
  winner.reserve(q);
  for(int r=0;r<q;++r){
   int sum=0,top=-1,second=-1,index=-1;
   for(int j=0,t=r;j<k;++j){
    int d=z[t];
    sum+=d;
    if(d>top){second=top;top=d;index=j;}
    else if(d>second)second=d;
    if(--t<0)t=q-1;
   }
   if(sum-top>=v)winner.push_back(-1);
   else if(sum-second>=v)winner.push_back(index);
   else winner.push_back(-2);
  }
 }
};
struct Opt{int q;vector<int> good;};
struct Local{
 const Period* data;
 vector<Opt> choices;
 int count;
 Local(const Period& f,int e):data(&f){
  int q=f.q;
  vector<char> allowed(q);
  for(int r=0;r<q;++r)allowed[r]=(f.winner[r]==-1||f.winner[r]==e);
  count=accumulate(allowed.begin(),allowed.end(),0);
  if(!count)return;
  while(q>1){
   int m=q/f.p;
   vector<char> next(m);
   vector<int> keep;
   for(int r=0;r<q;++r)if(allowed[r]){next[r%m]=1;keep.push_back(r);}
   int cnt=accumulate(next.begin(),next.end(),0);
   // No reason to use this modulus if every low-digit acceptor lifts to all p children.
   if(int(keep.size())<cnt*f.p)choices.push_back({q,move(keep)});
   q=m;allowed.swap(next);
  }
 }
};
struct Plan{
 Z M=1;
 size_t na=1,nb=1;
 vector<const Opt*> a,b;
 long double price(Z U)const{
   return 4.0L*na+4.0L*nb+(long double)U/M*na*nb;
 }
};
Plan choose(const vector<Local>& L,Z U){
 vector<bool> used(L.size());
 Plan t,best;
 for(;;){
  int w=-1; long double score=-1;
  const Opt* pick=nullptr;
  bool side=t.na<t.nb;
  for(size_t j=0;j<L.size();++j)if(!used[j]){
   for(const auto& o:L[j].choices){
    size_t n=o.good.size();
    if((side?t.na:t.nb)*n>maxlist || t.M>=limit/o.q)continue;
    long double merit=(log((long double)o.q/n))/(0.08L+log((long double)n));
    if(merit>score){score=merit;w=j;pick=&o;}
   }
  }
  if(w<0)break;
  used[w]=true;
  t.M*=pick->q;
  if(side){t.a.push_back(pick);t.na*=pick->good.size();}
  else {t.b.push_back(pick);t.nb*=pick->good.size();}
  if(t.price(U)<best.price(U))best=t;
 }
 return best;
}
vector<Z> sumlist(Z M,const vector<const Opt*>&group,size_t n){
 vector<Z> result(1,0);
 result.reserve(n);
 for(const Opt*o:group){
   int q=o->q,d=int(M/q%q),inv=1;
   while((N(d)*inv)%q!=1){++inv;assert(inv<q);}
   vector<Z> next;
   next.reserve(result.size()*o->good.size());
   for(int r:o->good){
    Z add=(M/q)*((N(r)*inv)%q);
    for(Z u:result){Z x=u+add;next.push_back(x>=M?x-M:x);}
   }
   result.swap(next);
 }
 assert(result.size()==n);
 return result;
}
struct Search{
 int k;
 vector<Period> basis;
 N tests=0;
 Z smallest;
 int index=-1;
 Search(int n):k(n),smallest(0){
  for(int p=2;p<=k;++p){
   bool prime=true;for(int r=2;r*r<=p;++r)if(p%r==0){prime=false;break;}
   if(prime)basis.emplace_back(p,k);
  }
 }
 long double density(int e)const{
  long double a=1;
  for(const auto&f:basis){
   int number=0;
   for(int r:f.winner)number+=(r==-1||r==e);
   a*=((long double)number)/f.q;
  }
  return a;
 }
 void one(int e){
  vector<Local> L;
  for(const auto&f:basis){L.emplace_back(f,e);if(!L.back().count)return;}
  sort(L.begin(),L.end(),[](const Local&x,const Local&y){
    return N(x.count)*y.data->q<N(y.count)*x.data->q;
  });
  auto t=choose(L,smallest);
  auto A=sumlist(t.M,t.a,t.na), B=sumlist(t.M,t.b,t.nb);
  if(A.size()>B.size())A.swap(B);
  sort(B.begin(),B.end());
  auto tryres=[&](Z n){
    for(;n<smallest;n+=t.M){
     if(n<Z(2*k))continue;
     ++tests;
     bool match=true,one=false;
     for(const auto&f:L){
      int u=f.data->winner[n%f.data->q];
      if(u==e)one=true;
      else if(u!=-1){match=false;break;}
     }
     if(match&&one){smallest=n;index=e;break;}
    }
  };
  for(Z a:A){
   // No wrap: 0 <= a+b < min(M,smallest)
   Z hi=min(t.M,smallest);
   if(a<hi){
     Z cutoff=hi-a;
     for(auto b:B){if(b>=cutoff)break;tryres(a+b);}
   }
   // Wrap: M <= a+b < M+min(M,smallest).
   Z lo=t.M-a; hi=lo+min(t.M,smallest);
   auto it=lower_bound(B.begin(),B.end(),lo);
   for(;it!=B.end()&&*it<hi;++it)tryres(*it-lo);
  }
 }
 void run(Z cap){
  vector<pair<long double,int>> rank;
  long double rho=0;
  for(int e=0;e<k;++e){long double x=density(e);rank.push_back({-x,e});rho+=x;}
  sort(rank.begin(),rank.end());
  assert(rho>0);
  Z U=cap;
  if(!U){
   U=2*k;
   while((long double)U*rho<2){assert(U<limit/2);U*=2;}
  }
  int passes=0;
  for(;;){
   ++passes;assert(U<limit);smallest=U+1;
   for(auto v:rank)one(v.second);
   if(index>=0||cap)break;
   assert(U<limit/4);U*=4;
  }
  cout<<k<<','<<(index<0?"NA":show(smallest))<<','<<index<<','<<tests<<','<<show(U)<<','<<passes<<endl;
 }
};
int main(int argc,char**argv){
 if(argc!=3 && argc!=4)return 2;
 int a=atoi(argv[1]),b=atoi(argv[2]);if(a<2||b<a||b>250)return 2;
 Z cap=argc==4?readcap(argv[3]):0;
 for(int k=a;k<=b;++k)Search(k).run(cap);
}

