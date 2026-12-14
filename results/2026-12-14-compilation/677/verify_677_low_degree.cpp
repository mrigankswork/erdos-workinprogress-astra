// g++ -std=c++17 -O3 verify_677_low_degree.cpp -lgmpxx -lgmp -o /tmp/low677
// /tmp/low677 7   or   /tmp/low677 64
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Z=mpz_class; using I=long; using W=__int128; using U=unsigned long;
static_assert(sizeof(long)==8);
const I T=1L<<18, P=65537;
I ft[P]; U ratios=0,windows=0,lines=0,trials=0,checks=0,roots=0;set<int> lengths;
Z pw(const Z& x,int a){Z z;mpz_pow_ui(z.get_mpz_t(),x.get_mpz_t(),a);return z;}
I sr(I n){assert(n>=0);I a=std::sqrt((double)n);while(W(a)*a>n)--a;while(W(a+1)*(a+1)<=n)++a;return a;}
I floorZ(const Z& x,const Z& y){assert(y>0);Z a;mpz_fdiv_q(a.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());assert(a.fits_slong_p());return a.get_si();}
Z product(Z x,int k){Z z=1;for(int i=1-k;i<k;i+=2)z*=x+i;return z;}
void test(int k,int d,const Z& u,const Z& v){
 int h=k/d; Z b=pw(u,d),a=pw(v,d); ++ratios; lengths.insert(k);
 // X < k + 2k * u * (2kd)^h, from the Runge inequality.
 Z cap=k+2*k*u*pw(Z(2*k*d),h);
 int B=mpz_sizeinbase(cap.get_mpz_t(),2);
 assert(pw(Z(3),h)*v>pw(Z(2),h)*u); // alpha<3/2
 Z S=Z(1)<<(2*B+48),N=(u*pw(S,h))/v,R;
 mpz_root(R.get_mpz_t(),N.get_mpz_t(),h);
 Z A=(k*k-1)*(R*R-S*S), H=6*R*S; // A/H=(k²-1)(R/S-S/R)/6
 assert(A>0); I K0=1+sr(floorZ(A,H)+1);
 I am=mpz_fdiv_ui(a.get_mpz_t(),P),bm=mpz_fdiv_ui(b.get_mpz_t(),P);
 Z g=R,f=S,p=1,q=0,p0=0,q0=1,nd=g/f;
 int sign=1; // updated below
 for(Z L=1;L<cap;L*=2){
  if(L<=2*k)continue; // X>4k
  ++windows;
  I K=K0+1+floorZ(Z(k*k),L);
  while((q*nd+q0)*K<=L){
    Z pn=p*nd+p0,qn=q*nd+q0; p0=p;p=pn;q0=q;q=qn;
    Z t0=g-nd*f;g=f;f=t0;sign=-sign;
    assert(f>0); nd=g/f;
  }
  assert(q>=1 && p*q0-p0*q==sign);
  Z inv=sign*q0;
  I D=floorZ((p*S-q*R)*L*T,S);
  I E=floorZ(q*T*A,L*H);
  I w=10+floorZ(q*T*pw(Z(k),4),pw(L,3));
  I lo=(min(D,2*D)-w)/T-1,hi=(max(D,2*D)+E+w)/T+1;
  assert(abs(D)<(1L<<29)&&E<(1L<<29)&&w<(1L<<29)&&max(abs(lo),abs(hi))<4096);
  auto visit=[&](I z,I left,I right,I den){
   assert(den>0);
   left=max(left,den);right=min(right,2*den);
   if(left>right)return;
   Z x0=(left*L+den-1)/den,x1=right*L/den;
   if(x1>=2*L)x1=2*L-1;
   Z step=inv*z-x0,rem;mpz_mod(rem.get_mpz_t(),step.get_mpz_t(),q.get_mpz_t());
   for(Z x=x0+rem;x<=x1;x+=q){
    if(x<=4*k || mpz_tstbit(x.get_mpz_t(),0)==(k&1))continue;
    Z y=(p*x-z)/q;if(y<x+2*k||mpz_tstbit(y.get_mpz_t(),0)==(k&1))continue;
    ++trials;
    if((am*ft[mpz_fdiv_ui(y.get_mpz_t(),P)]-bm*ft[mpz_fdiv_ui(x.get_mpz_t(),P)])%P)continue;
    ++checks;
    if(a*product(y,k)==b*product(x,k)){
     ++roots;gmp_printf("UNEXPECTED PRODUCT SOLUTION k=%d b/a=%Zd/%Zd X=%Zd Y=%Zd\n",k,b.get_mpz_t(),a.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());fflush(stdout);
    }
   }
  };
  for(I z=lo;z<=hi;z++){
   ++lines;
   if(!D){
    if(!z){if(E<=w)visit(z,1,2,1);}
    else if(z>0)visit(z,E-w,E+w,z*T);
    else visit(z,-E-w,-E+w,-z*T);
    continue;
   }
   I J=abs(D),c=D>0?z*T:-z*T;
   W delta=W(c)*c-4*W(D)*E, extra=4*W(J)*w;
   if(delta+extra<0)continue;
   assert(delta+extra<(W(1)<<62));
   I high=sr(I(delta+extra))+1,low=delta<=extra?0:sr(I(delta-extra));
   visit(z,c+low,c+high,2*J);
   visit(z,c-high,c-low,2*J);
  }
 }
}
int main(int argc,char**argv){
 int H=argc>1?atoi(argv[1]):7;assert(H>=1&&H<=100);
 // d>=11 impossible since 2^d > d H
 for(int k=7;k<=10*H;k++){
  map<pair<Z,Z>,int> L;
  for(int d=2;d<=10;d++){
   if(k%d || k/d>H || (1<<d)>=k)continue;
   vector<pair<Z,Z>> V{{1,1}};
   for(int p=2;p*p<=k;p++){
    bool prime=true;for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;
    if(!prime)continue;
    int e=0;for(int t=p;t<k;t*=p)if(k%t)++e;
    size_t size=V.size();
    for(int j=1;j*d<=e;j++){
     Z power=pw(Z(p),j);
     for(size_t i=0;i<size;i++){auto [u,v]=V[i];V.emplace_back(u*power,v);V.emplace_back(u,v*power);}
    }
   }
   for(auto [u,v]:V)if(u>v)L[{pw(u,d),pw(v,d)}]=d;
  }
  if(L.empty())continue;
  for(int x=0;x<P;x++){I s=1;for(int j=1-k;j<k;j+=2)s=s*(x+j+P)%P;ft[x]=s;}
  for(auto [r,d]:L){
   Z u,v;int l=mpz_root(u.get_mpz_t(),r.first.get_mpz_t(),d),j=mpz_root(v.get_mpz_t(),r.second.get_mpz_t(),d);
   assert(l&&j);
   test(k,d,u,v);
  }
  if(H<=10||k%10==0){printf("k=%d classes=%zu cumulative=%lu\n",k,L.size(),ratios);fflush(stdout);}
 }
 printf("H=%d lengths=%zu maxk=%d classes=%lu windows=%lu lines=%lu candidates=%lu exact_checks=%lu roots=%lu\n",H,lengths.size(),lengths.empty()?0:*lengths.rbegin(),ratios,windows,lines,trials,checks,roots);
 return roots!=0;
}
