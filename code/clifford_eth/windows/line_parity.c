#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 8192           /* bits, Laurent window, center at W/2 */
#define NW (W/64)
typedef struct{uint64_t w[NW];}P;
static void sh(const P*a,int k,P*r){memset(r,0,sizeof(P));for(int i=0;i<W;i++)if((a->w[i>>6]>>(i&63))&1){int j=i+k;if(j>=0&&j<W)r->w[j>>6]|=1ULL<<(j&63);}}
static void addmul(P*acc,const P*a,const int*ex,int ne){P t;for(int e=0;e<ne;e++){sh(a,ex[e],&t);for(int i=0;i<NW;i++)acc->w[i]^=t.w[i];}}
static int getb(const P*a,int i){i+=W/2;return (a->w[i>>6]>>(i&63))&1;}
int fe[16],nf,ge[16],ng,he[16],nh;
static void pal(int D,int*e,int*n){*n=0;for(int k=0;k<=D;k++)if(rand()&1){e[(*n)++]=k;if(k)e[(*n)++]=-k;}}
int main(int argc,char**argv){int seed=atoi(argv[1]);int T=atoi(argv[2]);srand(seed*7919+31);
 pal(1+rand()%3,fe,&nf);pal(1+rand()%3,ge,&ng);pal(rand()%3,he,&nh);
 static P a,b,a0,b0;memset(&a,0,sizeof a);memset(&b,0,sizeof b);
 a.w[(W/2)>>6]|=1ULL<<((W/2)&63); b=a; {P t;int e1[1]={1};sh(&a,1,&t);for(int i=0;i<NW;i++)b.w[i]^=t.w[i];}
 a0=a;b0=b; unsigned char*c=malloc(T+1);
 /* symplectic form CT[a0(1/Z) b + b0(1/Z) a] = sum_i a0_i b_i + b0_i a_i (same index) */
 for(int n=0;n<=T;n++){int s=0;for(int i=0;i<NW;i++)s^=__builtin_parityll((a0.w[i]&b.w[i])^(b0.w[i]&a.w[i]));c[n]=s;
  addmul(&a,&b,fe,nf);addmul(&b,&a,ge,ng);addmul(&a,&b,he,nh);}
 {int e=0,o=0;for(int n=1;n<=T;n++){if(c[n]){if(n%2)o++;else e++;}}printf("even_ones=%d odd_ones=%d\n",e,o);return 0;}
 /* best greedy clique inside [0,K] for K doubling */
 for(int K=8;K<=T;K*=2){int best=0;for(int tr=0;tr<400;tr++){int cl[64],k=1;cl[0]=0;int off=rand()%(K+1);
   for(int t=0;t<=K&&k<64;t++){int n=(t+off)%(K+1);int ok=1;for(int i=0;i<k;i++){int d=abs(n-cl[i]);if(d==0||!c[d]){ok=0;break;}}if(ok)cl[k++]=n;}
   if(k>best)best=k;}
  printf("seed=%d K=%d clique=%d\n",seed,K,best);}
}
