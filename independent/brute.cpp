// direct n-by-n: q(n,k) = first prime p>k with n mod p < p-k. prints n with q>=T, and band max.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  int k=atoi(argv[1]); u64 L=strtoull(argv[2],0,10),U=strtoull(argv[3],0,10); int T=atoi(argv[4]);
  std::vector<int> P; for(int p=k+1;p<2000;p++){bool pr=true;for(int d=2;d*d<=p;d++)if(p%d==0){pr=false;break;} if(pr)P.push_back(p);}
  int gmax=0; std::vector<u64> out; std::vector<std::pair<int,u64>> argm;
  #pragma omp parallel
  { int lmax=0; std::vector<u64> lo; std::vector<u64> am;
    #pragma omp for schedule(dynamic,1<<20)
    for(u64 n=L;n<=U;n++){
      int q=0; for(int p:P){ if((int)(n%(u64)p) < p-k){q=p;break;} }
      if(q>=T) lo.push_back(n);
      if(q>lmax){lmax=q; am.clear();} if(q==lmax) am.push_back(n);
    }
    #pragma omp critical
    { out.insert(out.end(),lo.begin(),lo.end());
      for(u64 n:am) argm.push_back({lmax,n}); if(lmax>gmax)gmax=lmax; }
  }
  std::sort(out.begin(),out.end());
  fprintf(stderr,"max=%d maximizers:",gmax); std::sort(argm.begin(),argm.end());
  for(auto&pr:argm) if(pr.first==gmax) fprintf(stderr," %llu",pr.second); fprintf(stderr,"\n");
  for(u64 n:out) printf("%llu\n",n);
}
