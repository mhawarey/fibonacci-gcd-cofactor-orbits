// count.c: same start rule, iteration and stopping order as paper7_trace.c / paper7_search_original.c,
// optimised (binary gcd, no division when g = 1). Mode "trace" prints one line per start exactly as
// paper7_trace.c does (for start-by-start comparison); mode "count" prints the number of starts per
// stopping reason and lists every start that returned (0) or reached the step cap (3).
// reason: 0 = returned to the start (cycle), 1 = first entry dropped below alpha,
//         2 = an entry exceeded 2^100, 3 = step cap reached.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned __int128 u128; typedef unsigned long long u64;

static inline int ctz128(u128 x){ u64 lo=(u64)x; return lo? __builtin_ctzll(lo) : 64+__builtin_ctzll((u64)(x>>64)); }
static inline u64 gcd64(u64 a,u64 b){
  if(!a) return b; if(!b) return a;
  int sh=__builtin_ctzll(a|b); a>>=__builtin_ctzll(a);
  do{ b>>=__builtin_ctzll(b); if(a>b){u64 t=a;a=b;b=t;} b-=a; }while(b);
  return a<<sh;
}
static inline u128 gcd128(u128 a,u128 b){
  if(((a|b)>>64)==0) return gcd64((u64)a,(u64)b);
  if(!a) return b; if(!b) return a;
  int sh=ctz128(a|b); a>>=ctz128(a);
  do{ b>>=ctz128(b); if(a>b){u128 t=a;a=b;b=t;} b-=a;
      if(((a|b)>>64)==0){ return ((u128)gcd64((u64)a,(u64)b))<<sh; } }while(b);
  return a<<sh;
}
static u128 isqrt128(u128 n){ u128 x=(u128)sqrtl((long double)n); while(x*x>n)x--; while((x+1)*(x+1)<=n)x++; return x;}
static void p128(FILE*f,u128 x){ char s[50]; int i=49; s[i]=0; if(!x){fputs("0",f);return;} while(x){s[--i]='0'+(int)(x%10);x/=10;} fputs(s+i,f); }

int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: count A0 A1 CAP trace|count\n");return 1;}
  u64 A0=strtoull(argv[1],0,10),A1=strtoull(argv[2],0,10); int CAP=atoi(argv[3]);
  int trace=strcmp(argv[4],"trace")==0;
  u128 M=((u128)1)<<100;
  u64 cnt[4]={0,0,0,0}, tested=0;
  for(u64 al=A0;al<=A1;al++){
    u128 u=al+1; u128 s=isqrt128(5*u*u); u128 v=(u+s)/2;
    { u128 x=u-1, y=v-1; if(!(5*x*x < (2*y-x)*(2*y-x))) v=v+1; }
    u128 a=al, b=v-1; if(b<1) continue; if(gcd128(a,b)!=1) continue;
    tested++;
    u128 X=a,Y=b; int k=0,i,reason=3;
    for(i=1;i<=CAP;i++){
      u128 g=gcd128(Y,X+1); u128 nx,ny;
      if(g==1){ nx=Y; ny=X+Y+1; } else { nx=Y/g; ny=(X+Y+1)/g; k++; }
      X=nx;Y=ny;
      if(Y>M){reason=2;break;} if(X<a){reason=1;break;} if(X==a&&Y==b){reason=0;break;} }
    int steps=i>CAP?CAP:i;
    if(trace){ printf("%llu %llu %d %d %d\n",(u64)a,(u64)b,steps,k,reason); }
    else { cnt[reason]++; if(reason==0||reason==3){ printf("R%d %llu %llu %d %d\n",reason,(u64)a,(u64)b,steps,k); } }
  }
  if(!trace){ printf("BLOCK %llu %llu tested %llu returned %llu dropped %llu overflow %llu cap %llu\n",A0,A1,tested,cnt[0],cnt[1],cnt[2],cnt[3]); }
  return 0;
}
