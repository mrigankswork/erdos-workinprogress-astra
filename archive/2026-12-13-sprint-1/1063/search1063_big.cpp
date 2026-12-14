#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <limits>
#include <numeric>
#include <string>
using namespace std;
using u64=uint64_t;
using uint=unsigned;
using u128=__uint128_t;
u128 parse(const char* s){u128 n=0;for(;*s;s++){if(*s<'0'||*s>'9')abort();n=n*10+(*s-'0');}return n; }
string decimal(u128 n){string w;do{w.push_back('0'+n%10);n/=10;}while(n);reverse(w.begin(),w.end());return w;}
struct Rule {
 int p, q, r, e; vector<unsigned char> ok;
};
bool prime(int p){for(int d=2;d*d<=p;d++) if(p%d==0)return false;return p>=2;}
int ipow(int p,int e){int n=1;while(e--)n*=p;return n;}
int inverse(int a,int q){
 int x=1,y=0,m=a,n=q;
 while(n){int t=m/n,z=m-t*n;m=n;n=z;z=x-t*y;x=y;y=z;}
 if(m!=1)abort();
 return (x%q+q)%q;
}
int main(int argc,char **argv){
 if(argc!=4 && argc!=5)return 2;
 int k0=atoi(argv[1]),k1=atoi(argv[2]);u128 cap=parse(argv[3]);
 unsigned LIM=(argc==5?atoi(argv[4]):100000);
 if(k0<2||k1>1000||k0>k1||cap<2u*(unsigned)k1||LIM<1)return 2;
 for(int k=k0;k<=k1;k++){
  vector<int> ps;
  for(int p=2;p<=k;p++) if(prime(p)) ps.push_back(p);
  u128 best=cap+1;u64 checked=0;int be=-1;
  for(int e=0;e<k;e++){
   int edge=max(e,k-1-e);
   vector<Rule> rr;
   u64 mod=1;
   for(int p:ps){
    int a=0,L=0,d=0,pow=1;
    vector<int> pa;
    while(pow<=k/p){pow*=p;pa.push_back(pow);a++;d+=(e%pow >= k%pow);if(pow<=edge)L++;}
    int T=(d?ipow(p,L+d):0);
    if(k%p==0){
      if(T==0)abort();
      if((u128)mod*T>cap || (u128)mod*T>UINT64_MAX)abort();
      mod*=T; continue;
    }
    int q=max(T,pow);
    vector<unsigned char> ok(q);
    for(int n=0;n<q;n++){
      bool yes=true;
      for(int b:pa)if(n%b>=k%b){yes=false;break;}
      if(!yes && T && n%T==e%T)yes=true;
      ok[n]=yes;
    }
    rr.push_back({p,q,k%p,e,std::move(ok)});
   }
   if(mod>cap) continue;
   vector<u64> R{(u64)e%mod};
   vector<char> used(rr.size(),false);
   while(mod<=cap && !R.empty()){
    int idx=-1,projB=0;vector<int> allowedB;
    double scoreB=0;
    for(unsigned i=0;i<rr.size();i++)if(!used[i]){
      Rule &u=rr[i];
      for(int proj=u.p;proj<=u.q;proj*=u.p){
        if((u128)mod*proj>UINT64_C(9000000000000000000))break;
        vector<unsigned char> mask(proj);
        for(int n=0;n<u.q;n++) if(u.ok[n])mask[n%proj]=1;
        vector<int> al;
        for(int z=0;z<proj;z++)if(mask[z])al.push_back(z);
        if(al.size()==(size_t)proj||al.size()*R.size()>LIM)continue;
        double score=log(double(proj)/al.size())/(log(1.+al.size())+.25);
        if(score>scoreB){scoreB=score;idx=i;projB=proj;allowedB=std::move(al);}
      }
    }
    if(idx<0)break;
    u64 modnext=mod*projB;
    int inv=inverse(mod%projB,projB);
    vector<u64> rn;rn.reserve(R.size()*allowedB.size());
    for(u64 rem:R){
      int v=rem%projB;
      for(int a:allowedB){
        int y=((long long)(a+projB-v)*inv)%projB;
        u64 n=rem+mod*y;
        if(n<best)rn.push_back(n);
      }
    }
    R.swap(rn);mod=modnext;used[idx]=true;
   }
   sort(rr.begin(),rr.end(),[](const Rule&a,const Rule&b){
    return double(a.r+1)/a.p<double(b.r+1)/b.p;
   });
   sort(R.begin(),R.end());
   for(u64 t:R){
     u128 n=t;
     if(n<2u*(unsigned)k)n+=((2u*(unsigned)k-n+mod-1)/mod)*mod;
     for(;n<best;n+=mod){
      checked++;bool ok=true;
      for(auto &u:rr)if(!u.ok[n%u.q]){ok=false;break;}
      if(ok){best=n;be=e;break;}
      if(mod>=best-n)break;
     }
   }
  }
  if(be<0) printf("%d,NA,NA,%llu\n",k,(unsigned long long)checked);
  else printf("%d,%s,%d,%llu\n",k,decimal(best).c_str(),be,(unsigned long long)checked);
  fflush(stdout);
 }
}
