// Independent certification of a supplied TSV. Uses only real coordinates;
// branches in prime order on the ENTIRE available domain, not on violations
// of the best k-term prefix. g++ -std=c++17 -O3 audit.cpp -o audit
// ./audit < results.tsv > audit.txt
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
int k,S;
long long nodes;
vector<int> primes;
set<vector<int>> found;
vector<vector<int>> rem;
void require(bool yes){if(!yes){cerr<<"Audit failed at k="<<k<<"\n";exit(1);}}
bool admissible(const vector<int>&v){
 for(int p:primes){
  if(p>(int)v.size())break;
  vector<int> hit(p);
  for(int x:v)hit[x%p]=1;
  if(accumulate(hit.begin(),hit.end(),0)==p)return false;
 }
 return true;
}
void certify(const vector<int>&v,int index){
 ++nodes;
 if((int)v.size()<k)return;
 int lo=accumulate(v.begin(),v.begin()+k,0);
 if(lo>S)return;
 if(lo==S || int(v.size())==k || index==(int)primes.size()){
   vector<int>a(v.begin(),v.begin()+k);
   if(admissible(a)){
     require(lo==S);
     found.insert(a);
   }
   return;
 }
 for(;index<(int)primes.size();++index){
   int p=primes[index];
   const vector<int> &mod=rem[index];
   vector<int> cost(p,0),counts(p,0);
   for(int i=0;i<(int)v.size();++i){
     int r=mod[v[i]];
     ++counts[r];
     if(i<k)cost[r]+=v[k]-v[i]; // lower bound on loss if this residue is removed
   }
   if(find(counts.begin(),counts.end(),0)!=counts.end()) continue;
   vector<int> w;w.reserve(v.size());
   for(int r=p-1;r>=1;--r){
     if(cost[r]>S-lo || int(v.size())-counts[r]<k)continue;
     w.clear();for(int x:v)if(mod[x]!=r)w.push_back(x);
     certify(w,index+1);
   }
   return;
 }
 vector<int> a(v.begin(),v.begin()+k);
 require(admissible(a)&&lo==S);
 found.insert(a);
}
int main(){
 string line;getline(cin,line);
 int g=0,old=0,last=0;
 vector<int> greedy;
 while(getline(cin,line)){
   istringstream row(line);
   int greedy_sum,cnt;
   long long ignore;
   require(bool(row>>k>>S>>greedy_sum>>cnt>>ignore));
   require(k==last+1&&k<=1000&&S>=old);
   last=k;
   int mx=S-old;
   // Independently generate all primes, including 2.
   primes.clear();rem.clear();
   for(int p=2;p<=k;++p){
      bool prime=true;for(int t=2;t<p;++t)if(!(p%t)){prime=false;break;}
      if(!prime)continue;
      primes.push_back(p);
      rem.emplace_back(mx+1);for(int x=0;x<=mx;++x)rem.back()[x]=x%p;
   }
   for(int x=greedy.empty()?0:greedy.back()+1;;++x){
     greedy.push_back(x);
     if(admissible(greedy)){g+=x;break;}
     greedy.pop_back();
   }
   require(g==greedy_sum);
   int a;char c;
   vector<int>witness;
   while(row>>a>>c){require(c==',');witness.push_back(a);}
   require((int)witness.size()==k && witness.front()==0 && is_sorted(witness.begin(),witness.end()));
   require(adjacent_find(witness.begin(),witness.end())==witness.end());
   require(accumulate(witness.begin(),witness.end(),0)==S && admissible(witness));
   vector<int> v(mx+1);iota(v.begin(),v.end(),0);
   found.clear();nodes=0;
   certify(v,0);
   require((int)found.size()==cnt && *found.begin()==witness);
   cout<<"k="<<k<<" S="<<S<<" G="<<g<<" distinct="<<cnt<<" nodes="<<nodes;
   if(cnt>1)for(auto &w:found){cout<<"\n";for(int x:w)cout<<x<<",";}
   cout<<endl;
   old=S;
 }
 require(last>0);
 cout<<"Certified all rows through k="<<last<<endl;
}

