// Erdos #1181: list every n in [L,U] with q(n,k) >= T, where q(n,k) = least prime not dividing (n+1)...(n+k).
// For a prime p>k: p | (n+1)...(n+k)  <=>  n mod p >= p-k.   Primes p<=k always divide.
// Meet in the middle over s chosen primes (the largest primes in (k,T)), CRT with modulus M>U.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u128 mulmod(u128 a,u128 b,u128 m){ // a,b<m<2^126 ; double-and-add
  u128 r=0; a%=m; while(b){ if(b&1){ r+=a; if(r>=m) r-=m;} a+=a; if(a>=m) a-=m; b>>=1;} return r;}
static long long inv(long long a,long long p){ long long t=0,nt=1,r=p,nr=a%p; while(nr){long long q=r/nr; tie(t,nt)=make_tuple(nt,t-q*nt); tie(r,nr)=make_tuple(nr,r-q*nr);} return (t%p+p)%p;}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: k L U T s\n");return 1;}
  int k=atoi(argv[1]); u64 L=strtoull(argv[2],0,10), U=strtoull(argv[3],0,10); int T=atoi(argv[4]); int s=atoi(argv[5]);
  vector<int> pr; for(int i=2;i<5000;i++){bool ok=true; for(int j=2;j*j<=i;j++) if(i%j==0){ok=false;break;} if(ok) pr.push_back(i);}
  vector<int> mid; for(int p:pr) if(p>k && p<T) mid.push_back(p);       // primes that must all divide
  sort(mid.rbegin(),mid.rend());
  if((int)mid.size()<s){fprintf(stderr,"not enough primes\n");return 1;}
  vector<int> S(mid.begin(),mid.begin()+s), rest(mid.begin()+s,mid.end());
  u128 M=1; for(int p:S) M*=p;
  if(!(M>(u128)U)){fprintf(stderr,"M<=U, use more primes\n");return 1;}
  if(M>>125){fprintf(stderr,"M too big\n");return 1;}
  vector<u128> c(s); for(int i=0;i<s;i++){ u128 Mi=M/S[i]; long long r=(long long)(Mi%S[i]); c[i]=mulmod(Mi,(u128)inv(r,S[i]),M);} 
  vector<int> I1,I2; for(int i=0;i<s;i++) (i%2?I2:I1).push_back(i);
  auto side=[&](const vector<int>&I){ vector<u128> v{0}; for(int i:I){ int p=S[i]; vector<u128> w; w.reserve(v.size()*k);
      u128 base=mulmod((u128)(p-k),c[i],M); for(u128 x:v){ u128 y=x+base; if(y>=M) y-=M; for(int j=0;j<k;j++){ w.push_back(y); y+=c[i]; if(y>=M) y-=M; } } v.swap(w);} return v; };
  vector<u128> A=side(I1), B=side(I2); sort(B.begin(),B.end());
  fprintf(stderr,"k=%d T=%d s=%d |A|=%zu |B|=%zu rest=%zu\n",k,T,s,A.size(),B.size(),rest.size());
  vector<pair<u64,int>> found; long long cand=0;
  #pragma omp parallel for schedule(dynamic,4096) reduction(+:cand)
  for(size_t ia=0;ia<A.size();ia++){
    u128 a=A[ia]; vector<pair<u64,int>> loc;
    for(int w=0;w<2;w++){ u128 lo=(u128)L+(w?M:0), hi=(u128)U+(w?M:0); if(hi<a) continue; u128 l2= lo>a? lo-a:0, h2=hi-a;
      for(auto it=lower_bound(B.begin(),B.end(),l2); it!=B.end() && *it<=h2; ++it){
        u64 n=(u64)(a+*it-(w?M:0)); cand++;
        bool ok=true; for(int p:rest) if(n%p<(u64)(p-k)){ok=false;break;}
        if(!ok) continue;
        int q=0; for(int p:pr) if(p>k && n%p<(u64)(p-k)){q=p;break;}
        loc.push_back({n,q}); } }
    if(!loc.empty()){
      #pragma omp critical
      found.insert(found.end(),loc.begin(),loc.end()); }
  }
  sort(found.begin(),found.end());
  fprintf(stderr,"candidates=%lld found=%zu\n",cand,found.size());
  for(auto&f:found) printf("%llu %d\n",f.first,f.second);
}
