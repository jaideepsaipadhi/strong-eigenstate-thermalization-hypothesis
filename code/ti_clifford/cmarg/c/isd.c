#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
// solve A x = b (F2), minimize/hit weighted weight sum(sizes*x)==target. Prange-style with random column order + random sparse free vars.
int R,C,T; static uint8_t A[20000][128]; static uint8_t b[20000]; int sz[128];
static uint64_t rng=88172645463325252ULL; static inline uint64_t xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d %d %d",&R,&C,&T)!=3)return 1;
  for(int j=0;j<C;j++) if(fscanf(f,"%d",&sz[j])!=1) return 1;
  char buf[256]; for(int i=0;i<R;i++){ if(fscanf(f,"%s %hhu",buf,&b[i])!=2) return 1; for(int j=0;j<C;j++) A[i][j]=buf[j]-'0'; }
  long iters=atol(argv[2]); int best=1<<30;
  // pre-reduce once to row echelon (independent rows)
  static uint8_t M[256][129]; int r=0; int perm[128];
  for(long it=0;it<iters;it++){
    for(int j=0;j<C;j++) perm[j]=j;
    for(int j=C-1;j>0;j--){int k=xr()%(j+1);int t=perm[j];perm[j]=perm[k];perm[k]=t;}
    // build reduced system on permuted columns using up to 256 independent rows
    r=0; static uint8_t W[20000][129];
    if(it==0){ for(int i=0;i<R;i++){ for(int j=0;j<C;j++) W[i][j]=A[i][j]; W[i][C]=b[i]; } }
    // gaussian on copy
    static uint8_t G[20000][129]; int nr=R; for(int i=0;i<nr;i++) memcpy(G[i],W[i],C+1);
    int pivcol[128]; int rank=0;
    for(int cc=0;cc<C && rank<nr;cc++){ int c=perm[cc]; int p=-1; for(int i=rank;i<nr;i++) if(G[i][c]){p=i;break;} if(p<0) continue;
      uint8_t tmp[129]; memcpy(tmp,G[p],C+1); memcpy(G[p],G[rank],C+1); memcpy(G[rank],tmp,C+1);
      for(int i=0;i<nr;i++) if(i!=rank && G[i][c]) for(int j=0;j<=C;j++) G[i][j]^=G[rank][j];
      pivcol[rank++]=c; }
    // consistency
    int bad=0; for(int i=rank;i<nr;i++) if(G[i][C]){bad=1;break;} if(bad){printf("inconsistent\n");return 0;}
    // free vars: random sparse (prob 1/8)
    uint8_t x[128]={0}; int isp[128]={0}; for(int i=0;i<rank;i++) isp[pivcol[i]]=1;
    for(int j=0;j<C;j++) if(!isp[j]) x[j]=(xr()&7)==0;
    for(int i=0;i<rank;i++){ int v=G[i][C]; for(int j=0;j<C;j++) if(!isp[j] && G[i][j] && x[j]) v^=1; x[pivcol[i]]=v; }
    int w=0; for(int j=0;j<C;j++) if(x[j]) w+=sz[j];
    if(w<best){best=w;}
    if(w==T){ printf("HIT n=%d x=",T); for(int j=0;j<C;j++) printf("%d",x[j]); printf("\n"); return 0; }
  }
  printf("no hit; best weight %d (target %d)\n",best,T); return 0;}
