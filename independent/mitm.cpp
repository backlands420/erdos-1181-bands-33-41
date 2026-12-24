// Exhaustive search (meet-in-the-middle over CRT classes) of all n in [L,U]
// such that every prime p with k < p < T divides some n+i, 1<=i<=k,
// i.e.  n mod p in {p-k,...,p-1}.  Equivalent to q(n,k) >= T.
// usage: mitm k L U T nA nB
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <parallel/algorithm>
#include <omp.h>
#include <chrono>
typedef unsigned long long u64; typedef __int128 i128; typedef unsigned __int128 u128;
static i128 inv_mod(i128 a, i128 m){ // a^{-1} mod m
  i128 g=m, x=0, x1=1, a1=a% m; if(a1<0)a1+=m;
  i128 b=a1; // ext euclid on (b, g)
  i128 r0=g, r1=b, s0=0, s1=1;
  while(r1){ i128 q=r0/r1, t=r0-q*r1; r0=r1; r1=t; t=s0-q*s1; s0=s1; s1=t; }
  if(r0!=1){fprintf(stderr,"not invertible\n"); exit(1);}
  s0%=m; if(s0<0)s0+=m; (void)x;(void)x1; return s0;
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  int k=atoi(argv[1]); u64 L=strtoull(argv[2],0,10), U=strtoull(argv[3],0,10);
  int T=atoi(argv[4]); int nA=atoi(argv[5]), nB=atoi(argv[6]);
  auto t0=std::chrono::steady_clock::now();
  std::vector<int> P; // primes k<p<T descending
  for(int p=T-1;p>k;p--){bool pr=p>1; for(int d=2;d*d<=p;d++) if(p%d==0){pr=false;break;} if(pr)P.push_back(p);}
  if((int)P.size()<nA+nB){fprintf(stderr,"too few primes\n");return 1;}
  std::vector<int> A(P.begin(),P.begin()+nA), B(P.begin()+nA,P.begin()+nA+nB), C(P.begin()+nA+nB,P.end());
  i128 MA=1, MB=1; for(int p:A)MA*=p; for(int p:B)MB*=p;
  if(MA>((i128)1<<62)||MB>((i128)1<<62)){fprintf(stderr,"modulus too big\n");return 1;}
  u64 mA=(u64)MA, mB=(u64)MB;
  u64 inv=(u64)inv_mod(MA%MB,MB);
  u64 ulo = L/mA; ulo = ulo>0? ulo-1:0; u64 uhi=U/mA+1; u64 W=uhi-ulo+1;
  if(W>=mB){fprintf(stderr,"W>=MB\n");return 1;}
  if((u128)mA*(uhi+1) >= ((u128)1<<64)){fprintf(stderr,"overflow risk\n");return 1;}
  fprintf(stderr,"k=%d T=%d |P|=%zu A=",k,T,P.size()); for(int p:A)fprintf(stderr,"%d ",p);
  fprintf(stderr,"B="); for(int p:B)fprintf(stderr,"%d ",p); fprintf(stderr,"|C|=%zu MA=%llu MB=%llu W=%llu\n",C.size(),mA,mB,W);
  // ---- B side: d_b = b*inv mod MB, b over CRT classes with b mod q in {q-k..q-1}
  // d mod q = (b mod q)*inv mod q ; d = sum r_j E_j mod MB
  size_t nDb=1; for(int i=0;i<nB;i++) nDb*=k;
  std::vector<std::vector<u64>> Bterm(nB, std::vector<u64>(k));
  for(int j=0;j<nB;j++){ u64 q=B[j]; u64 Mq=mB/q; u64 Eq=(u64)((u128)Mq*(u64)inv_mod(Mq%q,q)%mB);
    for(int t=0;t<k;t++){ u64 s=q-1-t; u64 r=(u64)((u128)s*(inv%q)%q); Bterm[j][t]=(u64)((u128)r*Eq%mB);} }
  std::vector<u64> D(nDb);
  // parallel over first index
  size_t per=nDb/k;
  #pragma omp parallel for schedule(dynamic)
  for(int t0i=0;t0i<k;t0i++){
    std::vector<int> idx(nB,0); idx[0]=t0i;
    for(size_t c=0;c<per;c++){
      u64 d=0; for(int j=0;j<nB;j++){ d+=Bterm[j][idx[j]]; if(d>=mB)d-=mB; }
      D[t0i*per+c]=d;
      for(int j=nB-1;j>=1;j--){ if(++idx[j]<k)break; idx[j]=0; }
    }
  }
  __gnu_parallel::sort(D.begin(),D.end());
  int shift=0; while(((mB>>shift)+1) > (u64)nDb*2) shift++;
  size_t nb=(mB>>shift)+2;
  std::vector<uint32_t> start(nb+1);
  { size_t i=0; for(size_t bk=0;bk<=nb;bk++){ while(i<nDb && (D[i]>>shift)<bk) i++; start[bk]=(uint32_t)i; } }
  if(nDb>=(1ull<<32)){fprintf(stderr,"D too big\n");return 1;}
  auto t1=std::chrono::steady_clock::now();
  fprintf(stderr,"B side %zu entries, %.1fs\n",nDb,std::chrono::duration<double>(t1-t0).count());
  // ---- A side
  std::vector<std::vector<u64>> Aal(nA, std::vector<u64>(k)), Abe(nA, std::vector<u64>(k));
  for(int i=0;i<nA;i++){ u64 p=A[i]; u64 Mp=mA/p; u64 Ep=(u64)((u128)Mp*(u64)inv_mod(Mp%p,p)%mA);
    for(int t=0;t<k;t++){ u64 s=p-1-t; u64 al=(u64)((u128)s*Ep%mA); Aal[i][t]=al; Abe[i][t]=(u64)((u128)al*inv%mB);} }
  std::vector<int> Cp(C.begin(),C.end());
  std::vector<u64> sols; u64 totHits=0, totLook=0;
  // outer two levels parallel
  int outer=k*k; if(nA<2){fprintf(stderr,"nA>=2 required\n");return 1;}
  #pragma omp parallel reduction(+:totHits,totLook)
  {
    std::vector<u64> mysols;
    #pragma omp for schedule(dynamic)
    for(int o=0;o<outer;o++){
      int t0i=o/k, t1i=o%k;
      // a, x at level 2
      u64 a=Aal[0][t0i], x=Abe[0][t0i];
      a+=Aal[1][t1i]; x+=Abe[1][t1i]; if(x>=mB)x-=mB; if(a>=mA){a-=mA; x = x? x-1 : mB-1;}
      // recursive odometer over levels 2..nA-1 using stacks
      int depth=nA-2;
      std::vector<u64> sa(depth+1), sx(depth+1); std::vector<int> it(depth,0);
      sa[0]=a; sx[0]=x;
      // initialize
      for(int l=0;l<depth;l++){ u64 na=sa[l]+Aal[l+2][0], nx=sx[l]+Abe[l+2][0]; if(nx>=mB)nx-=mB; if(na>=mA){na-=mA; nx= nx? nx-1: mB-1;} sa[l+1]=na; sx[l+1]=nx; }
      while(true){
        // leaf: a=sa[depth], x=sx[depth]
        u64 aa=sa[depth]; u64 e=sx[depth]+ulo%mB; if(e>=mB)e-=mB;
        totLook++;
        // window [e, e+W) mod mB
        u64 lo1=e, hi1=e+W; u64 wrapHi=0; bool wrap=false;
        if(hi1>mB){ wrap=true; wrapHi=hi1-mB; hi1=mB; }
        for(int pass=0;pass<(wrap?2:1);pass++){
          u64 lo= pass?0:lo1, hi= pass?wrapHi:hi1;
          size_t i=start[lo>>shift];
          while(i<nDb && D[i]<hi){
            u64 d=D[i]; i++;
            if(d<lo) continue;
            totHits++;
            u64 off = pass? (d+mB-e) : (d-e);
            u64 u=ulo+off; u64 n=aa+mA*u;
            if(n<L||n>U) continue;
            bool ok=true;
            for(int p:Cp){ if((int)(n%(u64)p) < p-k){ok=false;break;} }
            if(ok) mysols.push_back(n);
          }
        }
        // advance odometer
        int l=depth-1;
        while(l>=0){ if(++it[l]<k) break; it[l]=0; l--; }
        if(l<0) break;
        for(int m=l;m<depth;m++){ u64 na=sa[m]+Aal[m+2][it[m]], nx=sx[m]+Abe[m+2][it[m]]; if(nx>=mB)nx-=mB; if(na>=mA){na-=mA; nx= nx? nx-1: mB-1;} sa[m+1]=na; sx[m+1]=nx; }
        if(depth==0) break;
      }
    }
    #pragma omp critical
    sols.insert(sols.end(),mysols.begin(),mysols.end());
  }
  std::sort(sols.begin(),sols.end());
  auto t2=std::chrono::steady_clock::now();
  fprintf(stderr,"lookups=%llu hits=%llu sols=%zu time A=%.1fs total=%.1fs\n",totLook,totHits,sols.size(),
    std::chrono::duration<double>(t2-t1).count(),std::chrono::duration<double>(t2-t0).count());
  for(u64 n:sols) printf("%llu\n",n);
  return 0;
}
