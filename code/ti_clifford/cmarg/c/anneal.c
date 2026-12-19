#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
int R,C,T; static uint8_t G[4000][130]; int sz[130];
static uint64_t rng=0x9E3779B97F4A7C15ULL; static inline uint64_t xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static double ur(){return (xr()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d %d %d",&R,&C,&T)!=3)return 1;
  for(int j=0;j<C;j++) if(fscanf(f,"%d",&sz[j])!=1)return 1;
  char buf[300]; int bb; for(int i=0;i<R;i++){ if(fscanf(f,"%s %d",buf,&bb)!=2)return 1; for(int j=0;j<C;j++) G[i][j]=buf[j]-'0'; G[i][C]=bb; }
  rng^=atol(argv[2]);
  int piv[130],rank=0,isp[130]={0};
  for(int c=0;c<C&&rank<R;c++){int p=-1;for(int i=rank;i<R;i++)if(G[i][c]){p=i;break;} if(p<0)continue;
    uint8_t t[130];memcpy(t,G[p],C+1);memcpy(G[p],G[rank],C+1);memcpy(G[rank],t,C+1);
    for(int i=0;i<R;i++) if(i!=rank&&G[i][c]) for(int j=0;j<=C;j++) G[i][j]^=G[rank][j];
    piv[rank]=c;isp[c]=1;rank++;}
  for(int i=rank;i<R;i++) if(G[i][C]){printf("inconsistent\n");return 0;}
  int nf=0,fr[130]; for(int j=0;j<C;j++) if(!isp[j]) fr[nf++]=j;
  static uint8_t V[130][130]; uint8_t x0[130]={0};
  for(int i=0;i<rank;i++) x0[piv[i]]=G[i][C];
  for(int a=0;a<nf;a++){ memset(V[a],0,C); V[a][fr[a]]=1; for(int i=0;i<rank;i++) if(G[i][fr[a]]) V[a][piv[i]]=1; }
  uint8_t x[130]; long restarts=atol(argv[3]);
  for(long rs=0;rs<restarts;rs++){
    memcpy(x,x0,C); for(int a=0;a<nf;a++) if(xr()&1) for(int j=0;j<C;j++) x[j]^=V[a][j];
    int w=0; for(int j=0;j<C;j++) if(x[j]) w+=sz[j];
    double temp=20;
    for(int step=0;step<200000;step++){
      if(w==T){ printf("HIT n=%d x=",T); for(int j=0;j<C;j++) printf("%d",x[j]); printf("\n"); return 0;}
      int a=xr()%nf; int d=0; for(int j=0;j<C;j++) if(V[a][j]) d+= x[j]? -sz[j]: sz[j];
      int nw=w+d; double dc=abs(nw-T)-abs(w-T);
      if(dc<=0 || ur()<exp(-dc/temp)){ for(int j=0;j<C;j++) x[j]^=V[a][j]; w=nw; }
      temp*=0.99997; if(temp<0.3) temp=0.3;
    }
  }
  printf("no hit\n"); return 0;}
