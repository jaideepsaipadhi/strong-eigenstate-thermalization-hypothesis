// Exact descent-automaton certificate (cycle + pumping clique + chain BFS) for TI Clifford QCA, r=2q terms.
// Polys: 512-bit bitsets, exponent offset 256.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NWD 8
#define OFS 256
typedef struct{uint64_t w[NWD];}P;
static int R;static P coef[8];
static void pz(P*a){memset(a,0,sizeof *a);}
static int pbit(const P*a,int e){e+=OFS;return (a->w[e>>6]>>(e&63))&1;}
static void pset(P*a,int e){e+=OFS;if(e<0||e>=64*NWD){fprintf(stderr,"overflow\n");exit(1);}a->w[e>>6]^=1ULL<<(e&63);}
static void paddsh(P*a,const P*b,int s){ // a ^= b * y^s
 for(int i=0;i<64*NWD;i++)if((b->w[i>>6]>>(i&63))&1){int j=i+s;if(j<0||j>=64*NWD){fprintf(stderr,"ovf2\n");exit(1);}a->w[j>>6]^=1ULL<<(j&63);}}
static void pmulacc(P*a,const P*c,const P*b){for(int e=0;e<64*NWD;e++)if((c->w[e>>6]>>(e&63))&1)paddsh(a,b,e-OFS);}
typedef struct{P t[8];}S;
static void D(const S*st,int d,S*out){P seq[40];for(int i=0;i<R;i++)seq[i]=st->t[i];int n=d+2*R;
 for(int k=R;k<n;k++){pz(&seq[k]);for(int j=0;j<R;j++)pmulacc(&seq[k],&coef[j],&seq[k-R+j]);}
 for(int i=0;i<R;i++){pz(&out->t[i]);P*s=&seq[d+2*i];for(int e=-OFS;e<64*NWD-OFS;e++)if(pbit(s,e)&&!(e&1))pset(&out->t[i],e/2);}}
static int seq_(const S*a,const S*b){return memcmp(a,b,sizeof(P)*R)==0;}
static int ct(const S*s){return pbit(&s->t[0],0);}
// hash set
#define HS (1<<20)
static S*tab;static char*used;
static uint64_t hsh(const S*s){uint64_t h=1469598103934665603ULL;const uint64_t*p=(const uint64_t*)s->t;for(int i=0;i<R*NWD;i++){h^=p[i];h*=1099511628211ULL;}return h;}
static int hins(const S*s){uint64_t h=hsh(s)&(HS-1);while(used[h]){if(seq_(&tab[h],s))return 0;h=(h+1)&(HS-1);}used[h]=1;tab[h]=*s;return 1;}
static S run(S st,uint64_t nn,int nd){S o;for(int i=0;i<nd;i++){D(&st,nn&1,&o);st=o;nn>>=1;}return st;}
static S runc(S st,uint64_t km1,int L){S o;for(int i=0;i<L;i++){int b=1^((i<64?(km1>>i):0)&1);D(&st,b,&o);st=o;}return st;} // bits of 2^L-k, km1=k-1
static S runones(S st,int L){S o;for(int i=0;i<L;i++){D(&st,1,&o);st=o;}return st;}
int main(){int nc;if(scanf("%d %d",&R,&nc)!=2)return 1;
 for(int k=0;k<R;k++){pz(&coef[k]);int m;scanf("%d",&m);for(int i=0;i<m;i++){int e;scanf("%d",&e);pset(&coef[k],e);}}
 tab=malloc(sizeof(S)*HS);used=malloc(HS);
 S lv[600];
 for(int c=0;c<nc;c++){S s;for(int i=0;i<R;i++){pz(&s.t[i]);int m;scanf("%d",&m);for(int j=0;j<m;j++){int e;scanf("%d",&e);pset(&s.t[i],e);}}
  lv[0]=s;int i0=-1,per=0,n=1;
  while(n<599&&i0<0){D(&lv[n-1],0,&lv[n]);for(int j=0;j<n;j++)if(seq_(&lv[j],&lv[n])){i0=j;per=n-j;break;}n++;}
  if(i0<0){printf("%d nocycle\n",c);continue;}
  S x=lv[i0];int done=0;
  for(int Lp=per;Lp<=240&&!done;Lp+=per){int kmax=Lp<12?(1<<Lp):4096;
   for(int k=1;k<kmax&&!done;k++){S st=runc(x,(uint64_t)(k-1),Lp);int ok=-1;
    memset(used,0,HS);int m=0;
    while(m<2000){S fin=run(st,k-1,Lp+16);if(!ct(&fin)){ok=0;break;}if(!hins(&st)){ok=1;break;}st=runones(st,Lp);m++;}
    if(ok==1){printf("%d pump Lp=%d k=%d per=%d\n",c,Lp,k,per);done=1;}}}
  if(done){fflush(stdout);continue;}
  // chain BFS at levels 0..i0+per-1
  int res=0;
  for(int i=0;i<i0+per&&!res;i++){memset(used,0,HS);S*q=malloc(sizeof(S)*200000);int h=0,t=0;q[t++]=lv[i];hins(&lv[i]);int hit=0,full=0;
   while(h<t){S y=q[h++];if(ct(&y)){hit=1;break;}for(int d=0;d<2;d++){S z;D(&y,d,&z);if(hins(&z)){if(t>=200000){full=1;break;}q[t++]=z;}}if(full)break;}
   if(!hit&&!full)res=i+1;free(q);}
  if(res)printf("%d chain level=%d\n",c,res-1);else printf("%d unresolved per=%d\n",c,per);fflush(stdout);}}
