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
  int k=atoi(argv[1]); auto rd=[](const char*z){u128 v=0; while(*z) v=v*10+(*z++-'0'); return v;}; u128 L=rd(argv[2]), U=rd(argv[3]); int T=atoi(argv[4]); int s=atoi(argv[5]); int sx=argc>6?atoi(argv[6]):0;
  vector<int> pr; for(int i=2;i<5000;i++){bool ok=true; for(int j=2;j*j<=i;j++) if(i%j==0){ok=false;break;} if(ok) pr.push_back(i);}
  vector<int> mid; for(int p:pr) if(p>k && p<T) mid.push_back(p);       // primes that must all divide
  sort(mid.rbegin(),mid.rend());
  if((int)mid.size()<s){fprintf(stderr,"not enough primes\n");return 1;}
  vector<int> S(mid.begin(),mid.begin()+s+sx), rest(mid.begin()+s+sx,mid.end()); s+=sx;
  u128 M=1; for(int p:S) M*=p;
  if(!(M>(u128)U)){fprintf(stderr,"M<=U, use more primes\n");return 1;}
  if(M>>125){fprintf(stderr,"M too big\n");return 1;}
  vector<u128> c(s); for(int i=0;i<s;i++){ u128 Mi=M/S[i]; long long r=(long long)(Mi%S[i]); c[i]=mulmod(Mi,(u128)inv(r,S[i]),M);} 
  vector<int> I1,I2,IX; for(int i=0;i<s;i++){ if(i>=s-sx) IX.push_back(i); else (i%2?I2:I1).push_back(i);}
  auto side=[&](const vector<int>&I){ vector<u128> v{0}; for(int i:I){ int p=S[i]; vector<u128> w; w.reserve(v.size()*k);
      u128 base=mulmod((u128)(p-k),c[i],M); for(u128 x:v){ u128 y=x+base; if(y>=M) y-=M; for(int j=0;j<k;j++){ w.push_back(y); y+=c[i]; if(y>=M) y-=M; } } v.swap(w);} return v; };
  vector<u128> A=side(I1), B=side(I2), X=side(IX); sort(B.begin(),B.end());
  fprintf(stderr,"k=%d T=%d s=%d |A|=%zu |B|=%zu |X|=%zu rest=%zu\n",k,T,s,A.size(),B.size(),X.size(),rest.size());
  vector<pair<u128,int>> found; long long cand=0; sort(A.begin(),A.end());
  #pragma omp parallel for schedule(dynamic,1) reduction(+:cand)
  for(size_t ix=0;ix<X.size();ix++){
    u128 x=X[ix]; size_t j=lower_bound(A.begin(),A.end(),M-x)-A.begin(); // A[j..] wrap
    vector<pair<u128,int>> loc; size_t nA=A.size();
    for(int w=0;w<2;w++){
      u128 lo=L+(w?M:0), hi=U+(w?M:0);
      long long pb=(long long)B.size(); // pointer: first index with B[pb]>=lo-a'  (non-increasing)
      for(size_t t=0;t<nA;t++){
        u128 ap = t<nA-j ? A[j+t]+x-M : A[t-(nA-j)]+x;   // increasing in t
        if(ap>hi) break;
        u128 l2 = lo>ap? lo-ap:0, h2=hi-ap;
        while(pb>0 && B[pb-1]>=l2) pb--;
        for(size_t q=pb;q<B.size() && B[q]<=h2;q++){
          u128 n=ap+B[q]-(w?M:0); cand++;
          bool ok=true; for(int p:rest) if(n%p<(u128)(p-k)){ok=false;break;}
          if(!ok) continue;
          int qq=0; for(int p:pr) if(p>k && n%p<(u128)(p-k)){qq=p;break;}
          loc.push_back({n,qq}); } } }
    #pragma omp critical
    found.insert(found.end(),loc.begin(),loc.end());
  }
  sort(found.begin(),found.end());
  fprintf(stderr,"candidates=%lld found=%zu\n",cand,found.size());
  for(auto&f:found){ char b[50]; int i=49; b[i]=0; u128 v=f.first; do{ b[--i]='0'+(int)(v%10); v/=10;}while(v); printf("%s %d\n",b+i,f.second);}
}
