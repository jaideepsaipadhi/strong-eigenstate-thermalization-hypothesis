#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; int q; u128 MASK;
static u128 rot(u128 x,int k){k%=q;if(k<0)k+=q;if(!k)return x;return ((x<<k)|(x>>(q-k)))&MASK;}
static u128 mul(u128 a,u128 b){u128 r=0;for(int i=0;i<q;i++)if((b>>i)&1)r^=rot(a,i);return r;}
static u128 rev(u128 a){u128 r=0;for(int i=0;i<q;i++)if((a>>i)&1)r|=(u128)1<<((q-i)%q);return r;}
static int ct(u128 a){return a&1;}
static u128 pal(int D){u128 f=0;for(int k=0;k<=D;k++)if(rand()&1){f^=rot(1,k);if(k)f^=rot(1,-k);}return f;}
int main(int argc,char**argv){q=atoi(argv[1]);int seed=atoi(argv[2]);srand(seed*7919+q);MASK=(q==128)?~(u128)0:(((u128)1<<q)-1);
 u128 f=pal(1+rand()%3),g=pal(1+rand()%3),h=pal(rand()%3);
 u128 a0=1,b0=rot(1,1)^1; /* local pauli */
 int cap=1<<24; unsigned char*c=malloc(cap);
 u128 a=a0,b=b0;int P=0;
 for(int n=0;n<cap;n++){
  /* omega(v,w)=CT[rev(a0)*b + rev(b0)*a] */
  c[n]=ct(mul(rev(a0),b)^mul(rev(b0),a));
  /* step: (a,b)->(a+f b, b) ->(a, b+g a) -> (a+h b,b) */
  a^=mul(f,b); b^=mul(g,a); a^=mul(h,b);
  if(a==a0&&b==b0){P=n+1;break;}
 }
 if(!P){printf("q=%d seed=%d P>cap\n",q,seed);return 0;}
 int ones=0;for(int i=0;i<P;i++)ones+=c[i];
 /* greedy clique, several starts order */
 int best=0;int *cl=malloc(4096*sizeof(int));
 for(int trial=0;trial<60;trial++){int k=1;cl[0]=0;int off=rand()%P;
  for(int t=0;t<P&&k<4096;t++){int n=(t+off)%P;int ok=1;for(int i=0;i<k;i++){int dd=((n-cl[i])%P+P)%P;if(dd==0||!c[dd]){ok=0;break;}}if(ok)cl[k++]=n;}
  if(k>best)best=k;}
 /* subgroup cliques: r|P with c=1 on nonzero multiples of P/r */
 int sub=1;for(int r=2;r<=P;r++)if(P%r==0){int ok=1;for(int t=1;t<r;t++)if(!c[(long)t*(P/r)]){ok=0;break;}if(ok&&r>sub)sub=r;}
 double l=0;for(int x=P;x>1;x>>=1)l++;
 printf("q=%d seed=%d P=%d dens=%.3f greedy_omega=%d 2log2P=%.0f subgroup_clique=%d bound2q+1=%d\n",q,seed,P,(double)ones/P,best,2*l,sub,2*q+1);
}
