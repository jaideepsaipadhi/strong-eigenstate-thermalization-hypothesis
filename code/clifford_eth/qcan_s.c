#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 1536
#define NW (W/64)
#define MAXN 8
int n, mo[MAXN][MAXN][16], mn[MAXN][MAXN];
static uint64_t v0[MAXN][NW], v[MAXN][NW], nv[MAXN][NW];
static void shiftor(uint64_t *dst,const uint64_t *src,int s){
  if(s==0){for(int i=0;i<NW;i++)dst[i]^=src[i];return;}
  if(s>0){int w=s/64,b=s%64;for(int i=NW-1;i>=0;i--){uint64_t x=0;int j=i-w;if(j>=0){x=src[j]<<b; if(b&&j>0)x|=src[j-1]>>(64-b);} dst[i]^=x;}}
  else{int t=-s,w=t/64,b=t%64;for(int i=0;i<NW;i++){uint64_t x=0;int j=i+w;if(j<NW){x=src[j]>>b; if(b&&j<NW-1)x|=src[j+1]<<(64-b);} dst[i]^=x;}}
}
int main(){
  if(scanf("%d",&n)!=1)return 1;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){if(scanf("%d",&mn[r][c])!=1)return 1;for(int k=0;k<mn[r][c];k++)if(scanf("%d",&mo[r][c][k])!=1)return 1;}
  int N,ns; if(scanf("%d %d",&N,&ns)!=2)return 1;
  static char a[1<<15];
  for(int s=0;s<ns;s++){
    int nc; if(scanf("%d",&nc)!=1)return 1; memset(v0,0,sizeof v0);
    int base=W/2;
    for(int e=0;e<nc;e++)for(int j=0;j<n;j++){int b;if(scanf("%d",&b)!=1)return 1; if(b) v0[j][(base+e)/64]|=1ULL<<((base+e)%64);}
    memcpy(v,v0,sizeof v);
    for(int d=0;d<N;d++){
      int p=0;
      for(int q=0;q<n;q+=2) for(int i=0;i<NW;i++){uint64_t t=(v0[q][i]&v[q+1][i])^(v0[q+1][i]&v[q][i]); p^=__builtin_popcountll(t)&1;}
      a[d]=p; memset(nv,0,sizeof nv);
      for(int r=0;r<n;r++)for(int c=0;c<n;c++)for(int k=0;k<mn[r][c];k++) shiftor(nv[r],v[c],mo[r][c][k]);
      memcpy(v,nv,sizeof v);
    }
    if(getenv("SEQ")){for(int d=0;d<N;d++)putchar(48+a[d]);putchar(10);continue;}
    int flag=0;
    for(int p=1;p<=16;p<<=1){int ok=1;for(int m=1;m*p<N;m++)if(a[m*p]){ok=0;break;} if(ok){flag=p;break;}}
    printf("%d\n",flag);
  }
}
