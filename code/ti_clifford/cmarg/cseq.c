// commutation sequence c(d) on ring of L cells (L<=64) for TI Clifford from layer file; writes bytes to stdout
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int D,A[64][4][4],SH[64][2];
static inline uint64_t rot(uint64_t x,int s,int L,uint64_t m){s%=L;if(s<0)s+=L;return ((x<<s)|(x>>(L-s)))&m;}
int main(int c,char**v){FILE*f=fopen(v[1],"r");long code=strtol(v[2],0,16);int L=atoi(v[3]);long maxT=atol(v[4]);
 char buf[256];if(fscanf(f,"D %d\n",&D)!=1)return 1;
 for(int l=0;l<D;l++){char b[32];int s0,s1;if(fscanf(f,"%16s %d %d\n",b,&s0,&s1)!=3)return 1;for(int i=0;i<16;i++)A[l][i/4][i%4]=b[i]-'0';SH[l][0]=s0;SH[l][1]=s1;}
 uint64_t m=(L==64)?~0ULL:((1ULL<<L)-1);uint64_t w[4]={0,0,0,0};
 for(int cc=0;(code>>(4*cc));cc++){int b=(code>>(4*cc))&15;for(int a=0;a<4;a++)if(b>>a&1)w[a]|=1ULL<<cc;}
 uint64_t v0[4]={w[0],w[1],w[2],w[3]};
 unsigned char*out=malloc(maxT);long t=0;
 for(;;){ // comp order x0,x1,z0,z1 : symplectic pairs (0,2),(1,3)
  uint64_t s=(w[0]&v0[2])^(w[2]&v0[0])^(w[1]&v0[3])^(w[3]&v0[1]);out[t++]=__builtin_popcountll(s)&1;
  for(int l=0;l<D;l++){uint64_t n[4];for(int a=0;a<4;a++){n[a]=0;for(int b=0;b<4;b++)if(A[l][a][b])n[a]^=w[b];}
    n[0]=rot(n[0],SH[l][0],L,m);n[2]=rot(n[2],SH[l][0],L,m);n[1]=rot(n[1],SH[l][1],L,m);n[3]=rot(n[3],SH[l][1],L,m);
    for(int a=0;a<4;a++)w[a]=n[a];}
  if(w[0]==v0[0]&&w[1]==v0[1]&&w[2]==v0[2]&&w[3]==v0[3])break;
  if(t>=maxT){fprintf(stderr,"maxT hit\n");break;}}
 fwrite(out,1,t,stdout);fprintf(stderr,"L=%d T=%ld\n",L,t);return 0;}
