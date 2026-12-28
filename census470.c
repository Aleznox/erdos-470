/* Erdos problem 470: complete census of primitive weird numbers
 * n = 2^k * p * q * r * s (k>=1, p<q<r<s odd primes) with n <= 2^B.
 * Usage: ./census470 B   (terms on stdout, counts on stderr)
 *
 * Completeness.  Let n be primitive weird and m = n/s = 2^k p q r.
 * Every maximal proper divisor of n is deficient: if m' = n/t were
 * abundant and semiperfect, scaling a divisor subset summing to m'
 * by t would make n semiperfect; if abundant and not semiperfect,
 * m' would be a weird proper divisor.  Hence sigma(m) < 2m, and
 * abundance of n, sigma(m)(s+1) > 2 m s, gives
 *   Delta := sigma(n)-2n = sigma(m) - s*(2m-sigma(m)) > 0,
 * i.e. s < sigma(m)/(2m-sigma(m)).  The loops enumerate every
 * (k,p,q,r) with m*r < 2^B (needed since s>r), sigma(m)<2m, and
 * every prime s with r < s <= min(2^B/m, (sigma(m)-1)/(2m-sigma(m))).
 * Loop breaks only use n > 2^k p^4, n > 2^k p q^3, n > m r.
 * Maximal divisors n/p, n/q, n/r are automatically deficient
 * (their sigma-ratio is sigma(m)/m * (1+1/s)/(1+1/p) < 2, etc.);
 * n/2 is checked explicitly.
 *
 * Semiperfect test.  n is semiperfect iff some subset of its proper
 * divisors sums to n, iff some subset sums to Delta (complement).
 * Proper divisors are 2^i e (e | p q r s, 0<=i<=k, not both maximal).
 * Grouping by e, Delta must equal sum_e e t_e with
 * 0 <= t_e <= 2^(k+1)-1 (t_{pqrs} <= 2^k-1), and every such
 * representation gives a divisor subset via binary expansions of t_e.
 * can() decides this bounded knapsack exactly by recursion on the
 * sorted e's, using Rr[i] = a proved contiguous reachable interval
 * [0,Rr[i]] and Mm[i] = maximum reachable sum with e_0..e_i.
 *
 * Controls (this program): B=36 -> 52 terms; B=46 -> 82; B=48 -> 96
 * with 343,676,490 candidates, matching the published census of
 * David Balsa (erdosproblemaday vfs4u3, VERIFIED 2026-12-27), which
 * extended sen-ltd's classification below 2^36 (52 of this shape).
 * Credit for the reduction (n/s deficient) and the prior census:
 * Balsa; see README.md.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64;
typedef __int128 i128;
static u64 E[16], Rr[16], Mm[16], CAP[16];
static unsigned long long nodes;
static int can(u64 rem,int i){
 nodes++;
 if(rem<=Rr[i]) return 1;
 if(i==0) return 0;
 if(rem>Mm[i]) return 0;
 u64 e=E[i]; u64 cap=CAP[i];
 u64 thi=rem/e; if(thi>cap) thi=cap;
 u64 tlo=0;
 if(rem>Mm[i-1]) tlo=(rem-Mm[i-1]+e-1)/e;
 for(u64 t=thi+1;t-- > tlo;){
   if(can(rem-e*t,i-1)) return 1;
   if(t==0) break;
 }
 return 0;
}
static int cmp_u64(const void*a,const void*b){u64 x=*(u64*)a,y=*(u64*)b;return x<y?-1:x>y;}
int main(int argc,char**argv){
 int B=atoi(argv[1]); u64 L=1ULL<<B;
 int PMAX=8000000;
 char *comp=calloc(PMAX+1,1); int *primes=malloc(sizeof(int)*600000); int np=0;
 for(int i=2;i<=PMAX;i++) if(!comp[i]){primes[np++]=i; if((long long)i*i<=PMAX) for(long long j=1LL*i;j<=PMAX;j+=i) comp[j]=1;}
 // prime index via binary search on primes array for s range: use pointer scan
 u64 cand=0, terms=0, triples=0;
 for(int k=1;k<50;k++){
  u64 pow2=1ULL<<k; if(pow2>L/(3ULL*5*7*11)) break;
  u64 sig2=(1ULL<<(k+1))-1; u64 C=(1ULL<<(k+1))-1;
  for(int ip=1;ip<np;ip++){ u64 p=primes[ip];
   if(pow2*p*p*p*p>=L) break;
   for(int iq=ip+1;iq<np;iq++){ u64 q=primes[iq];
    if(pow2*p*q*q*q>=L) break;
    for(int ir=iq+1;ir<np;ir++){ u64 r=primes[ir];
     i128 m=(i128)pow2*p*q*r;
     if(m*r>=L) break;
     i128 sigma=(i128)sig2*(p+1)*(q+1)*(r+1);
     if(sigma>=2*m) continue;
     i128 def=2*m-sigma;
     u64 smax1=(u64)(L/(u64)m);
     u64 smax2=(u64)((sigma-1)/def);
     u64 smax=smax1<smax2?smax1:smax2;
     if(smax<=r) continue;
     if(smax>(u64)PMAX){fprintf(stderr,"smax exceeds sieve\n");return 1;}
     triples++;
     for(int is=ir+1;is<np && (u64)primes[is]<=smax;is++){
      u64 s=primes[is]; cand++;
      i128 Delta_i=sigma-(i128)s*def;
      if(Delta_i<=0) continue; // should not happen
      u64 Delta=(u64)Delta_i;
      // maximal divisor n/2 deficient? ratio check: sigma(n/2)<2*(n/2)=n
      // sigma(n/2)= (k==1?1:sig2/2 rounded: 2^k-1)*(p+1)(q+1)(r+1)(s+1)
      i128 sig_half=(i128)((1ULL<<k)-1)*(p+1)*(q+1)*(r+1)*(s+1);
      if(sig_half>=m*s) continue; // n/2 abundant => not primitive (or semiperfect)
      // build e divisors of pqrs
      u64 pr[4]={p,q,r,s}; int idx=0;
      for(int mask=0;mask<16;mask++){u64 e=1;for(int j=0;j<4;j++) if(mask>>j&1)e*=pr[j];E[idx++]=e;}
      qsort(E,16,sizeof(u64),cmp_u64);
      for(int i=0;i<16;i++) CAP[i]=(E[i]==p*q*r*s)?((1ULL<<k)-1):C;
      u64 R=0,M=0;
      for(int i=0;i<16;i++){ if(E[i]<=R+1) R+=E[i]*(u64)CAP[i]; Rr[i]=R; M+=E[i]*(u64)CAP[i]; Mm[i]=M; }
      if(!can(Delta,15)){
        terms++;
        printf("TERM n=%llu k=%d p=%llu q=%llu r=%llu s=%llu Delta=%llu\n",
          (unsigned long long)(m*s),k,(unsigned long long)p,(unsigned long long)q,
          (unsigned long long)r,(unsigned long long)s,(unsigned long long)Delta);
        fflush(stdout);
      }
     }
    }
   }
  }
 }
 fprintf(stderr,"B=%d triples=%llu cand=%llu terms=%llu nodes=%llu\n",B,
   (unsigned long long)triples,(unsigned long long)cand,(unsigned long long)terms,nodes);
 return 0;
}
