// Clifford QCA commutation sequences. stdin: M as 16 entries (row r, col c): count then offsets (-1..1 or wider)
// then N, then number of strings, each: ncells then for each cell 4 bits (x0 z0 x1 z1). Output per string: flag p (0 if none)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 4096   // cells capacity (bits) -> words
#define NW (W/64)
typedef struct { uint64_t c[4][NW]; } V;
int mo[4][4][8], mn[4][4];
static void shiftor(uint64_t *dst, const uint64_t *src, int s){ // dst ^= src shifted by s cells (s in [-3,3])
  if(s==0){for(int i=0;i<NW;i++)dst[i]^=src[i];return;}
  if(s>0){for(int i=NW-1;i>=0;i--){uint64_t v=src[i]<<s; if(i>0) v|=src[i-1]>>(64-s); dst[i]^=v;}}
  else{int t=-s; for(int i=0;i<NW;i++){uint64_t v=src[i]>>t; if(i<NW-1) v|=src[i+1]<<(64-t); dst[i]^=v;}}
}
int main(){
  for(int r=0;r<4;r++)for(int c=0;c<4;c++){scanf("%d",&mn[r][c]);for(int k=0;k<mn[r][c];k++)scanf("%d",&mo[r][c][k]);}
  int N,ns; scanf("%d %d",&N,&ns);
  static V v0,v,nv; static char a[1<<16];
  for(int s=0;s<ns;s++){
    int nc; scanf("%d",&nc); memset(&v0,0,sizeof v0);
    int base=W/2;
    for(int e=0;e<nc;e++)for(int j=0;j<4;j++){int b;scanf("%d",&b); if(b) v0.c[j][(base+e)/64]|=1ULL<<((base+e)%64);}
    v=v0;
    for(int d=0;d<N;d++){
      // pairing: sum over cells: x0*z0' + z0*x0' + x1*z1' + z1*x1'
      int p=0;
      for(int i=0;i<NW;i++){uint64_t t=(v0.c[0][i]&v.c[1][i])^(v0.c[1][i]&v.c[0][i])^(v0.c[2][i]&v.c[3][i])^(v0.c[3][i]&v.c[2][i]); p^=__builtin_popcountll(t)&1;}
      a[d]=p;
      memset(&nv,0,sizeof nv);
      for(int r=0;r<4;r++)for(int c=0;c<4;c++)for(int k=0;k<mn[r][c];k++) shiftor(nv.c[r],v.c[c],mo[r][c][k]);
      v=nv;
    }
    int flag=0;
    for(int p=1;p<=16;p<<=1){int ok=1; for(int n=1;n*p<N;n++) if(a[n*p]){ok=0;break;} if(ok){flag=p;break;}}
    printf("%d\n",flag);
  }
}
